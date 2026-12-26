import re

from collections import defaultdict
from collections.abc import Collection
from xml.dom import minidom

from ._xml import read_url as read_url, text_content


class BioCycDataSource(object):

    # URL = "http://websvc.biocyc.org/getxml?id={entity_id}"
    URL = "http://websvc.biocyc.org/getxml?id={entity_id}&detail=low"

    def __init__(self, entity=None):
        if entity is not None:
            entity_id = self.parse_entity(entity)
            url = self.URL.format(entity_id=entity_id)
            data = self.parse_ptools_xml(read_url(url))
            assert len(data) == 1
            self.data = data
        else:
            self.data = None

    @classmethod
    def parse_entity(cls, entity):
        collection = 'biocyc'
        idpttrn = r'[A-Z-0-9]+(?<!CHEBI)(\:)?[A-Za-z0-9+_.%-]+'
        uri1 = r'http://identifiers.org/biocyc/(?P<id>{})'.format(idpttrn)
        if isinstance(entity, str):
            if re.match(r'^{}$'.format(idpttrn), entity) is not None:
                return entity
            mobj = re.match(uri1, entity)
            if mobj is not None:
                return mobj.group('id')
            # mobj = re.match(uri2, entity)
            # if mobj is not None:
            #     return mobj.group('id')
        else:
            import ecell4_base
            if isinstance(entity, ecell4_base.core.Species) and entity.has_attribute(collection):
                return cls.parse_entity(entity.get_attribute(collection))
        return None  #XXX: Error

    @classmethod
    def link(cls, entity):
        entity_id = cls.parse_entity(entity)
        assert entity_id is not None
        return "http://identifiers.org/biocyc/{}".format(entity_id)

    @classmethod
    def __parse_ptools_xml(
            cls, node: minidom.Element, tags: Collection[str] | None = None,
            ignores: Collection[str] | None = None,
    ) -> list[dict[str, object]]:
        entries: list[dict[str, object]] = []
        for entry_node in node.childNodes:
            entry: dict[str, object] = {}
            repeated: defaultdict[str, list[object]] = defaultdict(list)
            if not isinstance(entry_node, minidom.Element):
                continue
            elif entry_node.tagName == 'coefficient':
                entries[-1]['coefficient'] = text_content(entry_node)
                continue
            elif tags is None or entry_node.tagName in tags:
                entry['type'] = entry_node.tagName
                entry['frameid'] = entry_node.getAttribute('frameid')
                entry['orgid'] = entry_node.getAttribute('orgid')

                if entry_node.hasAttribute("class"):
                    value = entry_node.getAttribute("class")
                    if value == 'true':
                        entry["class"] = True
                    elif value == 'false':
                        entry["class"] = False
                    else:
                        raise ValueError("Unknown value for 'class' attribute was given [{}]".format(value))

                for item in entry_node.childNodes:
                    if not isinstance(item, minidom.Element):
                        continue
                    elif item.tagName in ('common-name', ):
                        # item.getAttribute('datatype') == 'string':
                        assert item.tagName not in entry.keys()
                        value = text_content(item).strip()
                        entry[item.tagName] = value
                    elif item.tagName in ('synonym', 'ec-number'):
                        repeated[item.tagName].append(text_content(item).strip())
                    elif item.tagName in ('component', 'component-of', 'parent', 'gene', 'left', 'right', 'enzyme', 'reaction', 'instance', 'product'):
                        repeated[item.tagName].extend(cls.__parse_ptools_xml(item))
                    elif item.tagName in ('catalyzes', 'enzymatic-reaction'):
                        repeated[item.tagName].extend(cls.__parse_ptools_xml(item, ('Enzymatic-Reaction',)))
                    elif item.tagName == 'cml':
                        for molecule in item.childNodes:
                            if not isinstance(molecule, minidom.Element) or molecule.tagName != 'molecule':
                                continue
                            for field in molecule.childNodes:
                                if not isinstance(field, minidom.Element):
                                    continue
                                if field.tagName == 'formula':
                                    assert 'formula' not in entry
                                    entry['formula'] = field.getAttribute('concise')
                                elif field.tagName in ('float', 'string'):
                                    record = {
                                        'title': field.getAttribute('title'),
                                        'value': text_content(field),
                                    }
                                    if field.tagName == 'float':
                                        record['units'] = field.getAttribute('units')
                                    repeated[field.tagName].append(record)
            elif ignores is not None and entry_node.tagName in ignores:
                continue
            else:
                raise ValueError('Unknown tag name was given [{}].'.format(entry_node.tagName))
            entry.update(repeated)
            entries.append(entry)
        return entries

    @classmethod
    def parse_ptools_xml(cls, content: str | bytes) -> list[dict[str, object]]:
        doc = minidom.parseString(content)
        if doc.documentElement is None:
            raise ValueError("Expected a root element in the BioCyc response.")
        return cls.__parse_ptools_xml(doc.documentElement, ('Protein', 'Compound', 'Reaction', 'Gene'), ('metadata', ))


if __name__ == "__main__":
    src = BioCycDataSource('ECOLI:GLUCOSE-1-PHOSPHAT-CPLX')
    print(src.data)
    src = BioCycDataSource('ECOLI:EG10597-MONOMER')
    print(src.data)
    src = BioCycDataSource('ECOLI:GLC-1-P')
    print(src.data)
    src = BioCycDataSource('ECOLI:Glucopyranose')
    print(src.data)
    src = BioCycDataSource('ECOLI:GLUCOSE-1-PHOSPHAT-RXN')
    print(src.data)

    src = BioCycDataSource('ECOCYC:EG10597-MONOMER')  #XXX: "EcoCyc:EG10597-MONOMER" doesn't work.
    print(src.data)
    src = BioCycDataSource('ECOL316407:JW1164-MONOMER')
    print(src.data)
