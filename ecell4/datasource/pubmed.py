import re
import numbers

from collections.abc import Callable
from typing import Required, TypeVar, TypedDict, overload
from xml.dom import minidom

from . import _Entity, _Entry
from ._xml import read_url as read_url, text_content


class _Summary(TypedDict, total=False):
    ID: Required[str]
    AuthorList: list[str]
    Title: str
    Volume: str
    Issue: str
    Pages: str
    Source: str
    PubDate: str
    SO: str
    DOI: str
    FullJournalName: str


def description(entity: _Entity) -> list[list[_Entry]]:
    entity_id = PubMedDataSource.parse_entity(entity)
    if entity_id is not None:
        entry: list[_Entry] = []
        src = PubMedDataSource(entity)
        if src.data is None:
            return []
        entry.append(('PubMed', '{}'.format(entity_id), ' - '))
        entry.append(('Title', src.data.get('Title', '')))
        entry.append(('Author(s)', ', '.join(src.data.get('AuthorList', []))))
        entry.append(('Source', src.data.get('Source', '')))
        entry.append(('SO', src.data.get('SO', '')))
        entry.append(('DOI', 'https://doi.org/{}'.format(src.data.get('DOI', ''))))
        entry.append(('URL', src.link(entity_id)))
        return [entry]

    return []

class PubMedDataSource(object):

    def __init__(self, entity: _Entity | None = None) -> None:
        self.entity = entity

        if entity is not None:
            entity_id = self.parse_entity(entity)
            url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&id={}".format(entity_id)
            data = self.parse_esummary(read_url(url))
            assert len(data) == 1
            self.data = data[0]
            url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id={}&rettype=abstract".format(entity_id)
            abstract = self.parse_abstract(read_url(url))
            if len(abstract) == 0:
                self.abstract = ""
            else:
                assert len(abstract) == 1
                self.abstract = abstract[0]
        else:
            self.data = None
            self.abstract = ""

    @classmethod
    def parse_entity(cls, entity: object) -> str | None:
        # http://www.ebi.ac.uk/miriam/main/collections/MIR:00000015
        collection = 'pubmed'
        idpttrn = r'\d+'
        uri1 = r'https://www.ncbi.nlm.nih.gov/pubmed/(?P<id>{})'.format(idpttrn)
        uri2 = r'http://identifiers.org/pubmed/(?P<id>{})'.format(idpttrn)
        if isinstance(entity, numbers.Integral) and int(entity) >= 0:
            entity = str(entity)
        if isinstance(entity, str):
            if re.match(r'^{}$'.format(idpttrn), entity) is not None:
                return entity
            mobj = re.match(uri1, entity)
            if mobj is not None:
                return mobj.group('id')
            mobj = re.match(uri2, entity)
            if mobj is not None:
                return mobj.group('id')
        else:
            import ecell4_base
            if isinstance(entity, ecell4_base.core.Species) and entity.has_attribute(collection):
                return cls.parse_entity(entity.get_attribute(collection))
        return None  #XXX: Error

    @classmethod
    def link(cls, entity: _Entity) -> str:
        entity_id = cls.parse_entity(entity)
        assert entity_id is not None
        return 'https://www.ncbi.nlm.nih.gov/pubmed/{}'.format(entity_id)

    @classmethod
    def parse_esummary(cls, esummary: str | bytes) -> list[_Summary]:
        retval = []
        doc = minidom.parseString(esummary)
        for entry_node in doc.getElementsByTagName('DocSum'):
            entry: _Summary = {'ID': text_content(entry_node.getElementsByTagName('Id')[0])}
            for item in entry_node.getElementsByTagName('Item'):
                name = item.getAttribute('Name')
                if name in ('Title', 'Volume', 'Issue', 'Pages', 'Source', 'PubDate', 'SO', 'DOI', 'FullJournalName'):
                    if item.firstChild is not None:
                        entry[name] = text_content(item)
                elif name == 'AuthorList':
                    entry['AuthorList'] = [
                        text_content(author) for author in item.getElementsByTagName('Item')
                        if author.getAttribute('Name') == 'Author'
                    ]
            retval.append(entry)
        return retval

    @classmethod
    def parse_abstract(cls, efetch: str | bytes) -> list[str]:
        retval = []
        doc = minidom.parseString(efetch)
        for node in doc.getElementsByTagName('AbstractText'):
            retval.append(text_content(node))
        return retval

class Formatter(object):

    def __init__(self, entity: _Entity) -> None:
        entity_id = PubMedDataSource.parse_entity(entity)
        if entity_id is None:
            self.src = None
        else:
            self.src = PubMedDataSource(entity)

    @property
    def abstract(self) -> str:
        return self.src.abstract if self.src is not None else ""

    def __str__(self) -> str:
        if self.src is None or self.src.data is None:
            return ""
        authors = ', '.join(self.src.data.get('AuthorList', []))
        year = self.src.data.get('PubDate', '').strip().split(' ')[0]
        data = {key: self.src.data.get(key, '') for key in ('Title', 'FullJournalName', 'Issue', 'Volume', 'Pages', 'DOI', 'ID')}
        return "{Authors}, {Title} {FullJournalName}, {Issue}({Volume}), {Pages}, {Year}. {DOI}. PubMed MPID: {ID}.".format(Authors=authors, Year=year, **data)

    def _ipython_display_(self) -> None:
        if self.src is None or self.src.data is None:
            return
        from IPython.display import display, Markdown
        authors = ', '.join(self.src.data.get('AuthorList', []))
        year = self.src.data.get('PubDate', '').strip().split(' ')[0]
        doi_url = 'https://doi.org/{}'.format(self.src.data.get('DOI', ''))
        url = self.src.link(self.src.data['ID'])
        data = {key: self.src.data.get(key, '') for key in ('Title', 'FullJournalName', 'Issue', 'Volume', 'Pages', 'DOI', 'ID')}
        if data["Issue"] != "":
            data["Issue"] = "**{}**".format(data["Issue"])
        if data["FullJournalName"] != "":
            data["FullJournalName"] = "*{}*".format(data["FullJournalName"])
        text = "{Authors}, {Title} {FullJournalName}, {Issue}({Volume}), {Pages}, {Year}. [{DOI}]({DOI_URL}). PubMed PMID: [{ID}]({URL}).".format(Authors=authors, Year=year, DOI_URL=doi_url, URL=url, **data)
        display(Markdown(text))

_E = TypeVar("_E")
_T = TypeVar("_T")


@overload
def citation(entity: _Entity) -> Formatter: ...


@overload
def citation(entity: _E, formatter: Callable[[_E], _T]) -> _T: ...


def citation(entity, formatter=Formatter):
    return formatter(entity)


if __name__ == "__main__":
    print(description("8752322"))
