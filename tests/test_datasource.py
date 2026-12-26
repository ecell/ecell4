from typing import assert_type

import pytest

from ecell4.datasource import citation, pubmed
from ecell4.datasource.biocyc import BioCycDataSource
from ecell4.datasource.biogrid import biogridDataSource


def test_citation_with_optional_fields(monkeypatch: pytest.MonkeyPatch) -> None:
    summary = """<DocSum>
        <Id>123</Id>
        <Item Name="Title">A <i>short</i> title</Item>
        <Item Name="AuthorList"><Item Name="Author">Lee</Item></Item>
        <Item Name="PubDate">2020 May</Item>
        <Item Name="Issue"/>
    </DocSum>"""
    abstract = "<AbstractText>Part one <![CDATA[& two]]>.</AbstractText>"

    def read_url(url: str) -> str:
        return summary if "esummary" in url else abstract

    monkeypatch.setattr(pubmed, "read_url", read_url)
    formatted = assert_type(citation("123"), pubmed.Formatter)
    assert formatted.abstract == "Part one & two."
    assert "Lee, A short title" in str(formatted)
    assert "2020" in str(formatted)
    assert str(citation("not an identifier")) == ""
    assert citation("not an identifier").abstract == ""
    assert assert_type(citation("123", formatter=int), int) == 123


def test_repeated_xml_fields_stay_separate_from_scalar_fields() -> None:
    xml = """<root>
        <Compound frameid="X" class="false">
            <common-name>Example</common-name>
            <synonym>One</synonym><synonym>Two</synonym>
            <cml><molecule>
                <float title="a" units="s">1</float>
                <float title="b" units="s">2</float>
            </molecule></cml>
        </Compound>
    </root>"""
    entry, = BioCycDataSource.parse_ptools_xml(xml)
    assert entry["class"] is False
    assert entry["common-name"] == "Example"
    assert entry["synonym"] == ["One", "Two"]
    assert entry["float"] == [
        {"title": "a", "units": "s", "value": "1"},
        {"title": "b", "units": "s", "value": "2"},
    ]


def test_group_interactions(monkeypatch: pytest.MonkeyPatch) -> None:
    source = biogridDataSource("unused")
    records = [{"symB": {"name": "X"}}, {"symB": {"name": "X"}}]
    monkeypatch.setattr(source, "interactions", lambda genes, org: records)
    assert source.interactor()["X"]["interactions"] == records
