"""UniProtAnnotator annotates structures from UniProtKB entries in Python."""

import gc
import gzip
from pathlib import Path

import pytest

DATA_DIR = Path(__file__).resolve().parents[2] / "data"


def _read_entry_text(accession: str) -> str:
    path = DATA_DIR / "uniprot" / f"{accession}.json.gz"
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return handle.read()


@pytest.fixture
def mpro():
    """Read PDB entry 6LU7 (SARS-CoV-2 main protease with the N3 inhibitor)."""
    from openeye import oechem

    mol = oechem.OEGraphMol()
    assert oechem.OEReadMolecule(oechem.oemolistream(str(DATA_DIR / "6LU7.pdb")), mol)
    return mol


@pytest.fixture
def polyprotein():
    """Parse UniProtKB entry P0DTD1 (SARS-CoV-2 replicase polyprotein 1ab)."""
    from vallis.bio.annotation import UniProtEntry

    return UniProtEntry.FromJson(_read_entry_text("P0DTD1"))


def test_annotate_aligns_chain_a_and_yields_typed_annotations(mpro, polyprotein) -> None:
    from vallis.bio.annotation import UniProtAnnotator
    from vallis.chem.annotation import SiteAnnotation

    result = UniProtAnnotator().Annotate(mpro, polyprotein)

    assert result.report.aligned[0].chain == "A"
    assert result.report.aligned[0].reference_id == "UniProtKB:P0DTD1"
    assert "C" in [skipped.chain for skipped in result.report.skipped_chains]
    annotations = list(result.set)
    assert annotations
    assert any(isinstance(annotation, SiteAnnotation) for annotation in annotations)


def test_isoform_none_is_the_canonical(mpro, polyprotein) -> None:
    from vallis.bio.annotation import UniProtAnnotator

    with_none = UniProtAnnotator().Annotate(mpro, polyprotein, None)
    without = UniProtAnnotator().Annotate(mpro, polyprotein)

    assert len(with_none.set) == len(without.set)


def test_annotate_into_adds_to_the_callers_set(mpro, polyprotein) -> None:
    from vallis.bio.annotation import UniProtAnnotator
    from vallis.chem.annotation import AnnotationSet, annotate_from_header

    annotation_set = AnnotationSet()
    header_ids = annotate_from_header(mpro, annotation_set)
    report = UniProtAnnotator().AnnotateInto(mpro, polyprotein, None, annotation_set)

    assert report.aligned[0].chain == "A"
    assert len(annotation_set) > len(header_ids)
    assert all(annotation_id in annotation_set for annotation_id in header_ids)


def test_options_filter_feature_types(mpro, polyprotein) -> None:
    from vallis.bio.annotation import UniProtAnnotator, UniProtAnnotatorOptions
    from vallis.chem.annotation import RegionAnnotation

    options = UniProtAnnotatorOptions()
    options.feature_types = ["Active site"]
    options.annotate_differences = False

    result = UniProtAnnotator(options).Annotate(mpro, polyprotein)

    assert tuple(options.feature_types) == ("Active site",)
    assert len(result.set) > 0
    assert not any(isinstance(annotation, RegionAnnotation) for annotation in result.set)


def test_design_unit_maps_carry_the_protein_component(mpro, polyprotein) -> None:
    from openeye import oechem

    from vallis.bio.annotation import UniProtAnnotator

    ligand, protein, water, other = (oechem.OEGraphMol() for _ in range(4))
    assert oechem.OESplitMolComplex(ligand, protein, water, other, mpro)
    design_unit = oechem.OEDesignUnit(protein, ligand)

    result = UniProtAnnotator().Annotate(design_unit, polyprotein, None)

    maps = result.set.SequenceMaps()
    assert len(maps) > 0
    assert all(sequence_map.GetComponent() == "protein" for sequence_map in maps)


def test_unlisted_isoform_is_a_value_error(mpro, polyprotein) -> None:
    from vallis.bio.annotation import UniProtAnnotator, UniProtEntry

    isoform = UniProtEntry.FromJson(_read_entry_text("P00533-2"))

    with pytest.raises(ValueError, match=r"^isoform P00533-2 is not listed in P0DTD1$"):
        UniProtAnnotator().Annotate(mpro, polyprotein, isoform)


def test_set_and_report_outlive_their_result(mpro, polyprotein) -> None:
    from vallis.bio.annotation import UniProtAnnotator

    result = UniProtAnnotator().Annotate(mpro, polyprotein)
    annotation_set = result.set
    aligned = result.report.aligned
    size = len(annotation_set)
    del result
    gc.collect()

    assert annotation_set.thisown
    assert len(annotation_set) == size
    assert aligned[0].chain == "A"
