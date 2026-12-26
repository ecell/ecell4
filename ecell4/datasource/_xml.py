"""XML response helpers shared by the data sources."""

from urllib.request import urlopen
from xml.dom.minidom import Element, Text


def read_url(url: str) -> str:
    with urlopen(url) as response:
        return response.read().decode("utf-8")


def text_content(element: Element) -> str:
    """Read text, including text inside inline markup and CDATA sections."""
    parts = []
    for child in element.childNodes:
        if isinstance(child, Text):
            parts.append(child.data)
        elif isinstance(child, Element):
            parts.append(text_content(child))
    return "".join(parts)
