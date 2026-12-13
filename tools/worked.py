"""Use the example index, prose, source and data directly in both manuals."""
from pathlib import Path
import re

examples = Path(__file__).resolve().parents[1]/"examples"


def groups():
    sections = (examples/"README.md").read_text().split("\n## ")[1:]
    entries = {}
    for section in sections:
        heading, body = section.split("\n", 1)
        entries[heading] = re.findall(r"\[([^]]+)\]\(([\w-]+)/\)", body)
    names = [name for group in entries.values() for title, name in group]
    if sorted(names) != sorted(p.parent.name for p in examples.glob("*/example.py")):
        raise ValueError("List every calculation exactly once in examples/README.md")
    return entries


def calculations():
    return [entry for group in groups().values() for entry in group]


def listings(name):
    directory = examples/name
    for file, lang in [("generate.py", "python"), ("input.dat", "text"), ("example.py", "python"),
                       ("example.cpp", "cpp"), ("reference.dat", "text"), ("reference.py", "python")]:
        path = directory/file
        if file in ("example.cpp", "generate.py", "reference.py") and not path.exists():
            continue
        body = path.read_text().rstrip()
        lines = body.splitlines()
        if lang == "text" and len(lines) > 16:
            if file == "input.dat" and not (directory/"generate.py").exists():
                raise ValueError(f"{name}: include a generator for the long input")
            body = "\n".join(lines[:5]+[f"# ... {len(lines)-8} lines omitted ..."]+lines[-3:])
        yield file, f"```{lang}\n{body}\n```"


def on_files(files, config):
    """MkDocs hook: publish virtual pages, keeping the checkout free of copies."""
    from mkdocs.structure.files import File

    def page(title, name, text):
        uri = f"examples/{name}.md"
        files.append(File.generated(config, uri, content=text))
        return {title: uri}

    nav = []
    for title, name in [("By problem", "README"), ("By operation", "operations")]:
        text = (examples/f"{name}.md").read_text().replace("../docs/figures/", "../figures/")
        item = page(title, "index" if name == "README" else name, re.sub(r"\]\(([\w-]+)/\)", r"](\1.md)", text))
        if name == "README":
            nav.append(item)
    for heading, group in groups().items():
        pages = []
        for title, name in group:
            text = (examples/name/"README.md").read_text().replace("../../docs/figures/", "../figures/")
            text += f"\n## Input data, programs and reference results\n\nDirectory: `examples/{name}`.\n"
            for file, listing in listings(name):
                text += f"\n**{file}**\n\n{listing}\n"
            pages.append(page(title, name, text))
        nav.append({heading: pages})
    config.nav.insert(1, {"II · Worked calculations": nav})


def on_page_markdown(markdown, page, **kwargs):
    if page.file.src_uri.startswith("examples/"):
        return markdown
    text = markdown.replace("(../examples/README.md)", "(examples/index.md)")
    text = text.replace("(../examples/operations.md)", "(examples/operations.md)")
    return re.sub(r"\]\(\.\./examples/([\w-]+)/\)", r"](examples/\1.md)", text)


def on_page_content(html, **kwargs):
    """Use the same captions as Pandoc and link to the full-resolution figures."""
    return re.sub(
        r'<p><img alt="([^"]+)" src="([./\w-]+\.png)" /></p>',
        r'<figure><a href="\2"><img class="my-2" alt="\1" src="\2" /></a>'
        r'<figcaption class="figure-caption" aria-hidden="true">\1</figcaption></figure>',
        html)
