"""The vallis.bio.annotation module loads and builds on vallis.chem.annotation."""

import inspect


def test_annotation_imports_and_shares_chem_annotation_classes() -> None:
    from vallis.bio import annotation
    from vallis.chem import annotation as chem_annotation

    assert annotation.__name__ == "vallis.bio.annotation"
    assert chem_annotation.AnnotationSet is not None


def test_proxy_imports_chem_annotation_module() -> None:
    """The extension's proxy imports vallis-chem's annotation proxy.

    vallis-bio's ``annotation.i`` %imports vallis-chem's ``annotation.i``, a
    file of the same name. Were the %import to find vallis-bio's own file,
    SWIG would skip it silently and the proxy would not import vallis-chem's
    module, so chem's annotation types would not be shared.
    """
    from vallis.bio import _annotation

    assert "import vallis.chem._annotation" in inspect.getsource(_annotation)
