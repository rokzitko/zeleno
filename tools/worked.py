"""Use the example index, prose, source and data directly in both manuals."""
from pathlib import Path
import re

examples = Path(__file__).resolve().parents[1]/"examples"


def calculations():
    entries = re.findall(r"\[([^]]+)\]\(([\w-]+)/\)", (examples/"README.md").read_text())
    names = [name for title, name in entries]
    if sorted(names) != sorted(p.parent.name for p in examples.glob("*/example.py")):
        raise ValueError("List every calculation exactly once in examples/README.md")
    return entries


def listings(name):
    directory = examples/name
    for file, lang in [("input.dat", "text"), ("example.py", "python"),
                       ("example.cpp", "cpp"), ("reference.dat", "text")]:
        path = directory/file
        if file == "example.cpp" and not path.exists():
            continue
        yield file, f"```{lang}\n{path.read_text().rstrip()}\n```"


def on_files(files, config):
    """MkDocs hook: publish virtual pages, keeping the checkout free of copies."""
    from mkdocs.structure.files import File

    nav = []

    def page(title, name, text):
        uri = f"examples/{name}.md"
        files.append(File.generated(config, uri, content=text))
        nav.append({title: uri})

    for title, name in [("By problem", "README"), ("By operation", "operations")]:
        text = (examples/f"{name}.md").read_text()
        page(title, "index" if name == "README" else name, re.sub(r"\]\(([\w-]+)/\)", r"](\1.md)", text))
    for title, name in calculations():
        text = (examples/name/"README.md").read_text()
        text += f"\n## Reproduce the calculation\n\nDirectory: `examples/{name}`.\n"
        for file, listing in listings(name):
            text += f"\n**{file}**\n\n{listing}\n"
        page(title, name, text)
    config.nav.append({"Worked examples": nav})


def on_page_markdown(markdown, page, **kwargs):
    if page.file.src_uri.startswith("examples/"):
        return markdown
    text = markdown.replace("(../examples/README.md)", "(examples/index.md)")
    text = text.replace("(../examples/operations.md)", "(examples/operations.md)")
    return re.sub(r"\]\(\.\./examples/([\w-]+)/\)", r"](examples/\1.md)", text)
