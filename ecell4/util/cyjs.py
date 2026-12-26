import uuid
import json
import re
from importlib.resources import files
from collections import defaultdict
from jinja2 import Template
from IPython.display import display, HTML

def init_cyjs() -> None:
    html = files("ecell4.util").joinpath("templates/init_cyjs.js").read_text(encoding="utf-8")
    display(HTML(html))

def plot_species(species) -> None:
    nodes = []
    edges = []
    binds = defaultdict(list)

    usps = species.units()
    for usp in usps:
        nodes.append({ 'data': { 'id': usp.name(), 'name': usp.name() } })
        components = usp.serial()[len(usp.name())+1:-1]
        # print components
        for component in components.split(","):
            node_id = component + "_" + usp.name()
            node = {"id": node_id, "parent": usp.name(), "name": component}
            binding = re.search(r"\^[0-9]+", component)
            state = re.search(r"=[a-zA-Z0-9]+", component)
            if binding:
                binds[binding.group()].append(node_id)
                node["name"] = node["name"].replace(binding.group(), "")
            if state and state.group() in ("=U", "=P"):
                node["name"] = node["name"].replace(state.group(), "")
                node["faveColor"] = "#FFFFFF" if state.group() == "=U" else "#FF0000"
                node["faveShape"] = "rectangle"
            nodes.append({"data": node})

    # print json.dumps(nodes)
    for i in binds.items():
        edges.append({ 'data': { 'id': i[0], 'source': i[1][0], 'target': i[1][1] } })
    # print json.dumps(edges)

    template = Template(files("ecell4.util").joinpath("templates/template.html").read_text(encoding="utf-8"))
    html = template.render(nodes=json.dumps(nodes), edges = json.dumps(edges), uuid="cy" + str(uuid.uuid4()))
    display(HTML(html))
