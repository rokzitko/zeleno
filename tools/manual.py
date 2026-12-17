"""Build the offline manual from the website chapters and the executed examples."""
import argparse
from pathlib import Path
import re
import subprocess
from worked import calculations, examples, listings

root = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser()
parser.add_argument("--output", type=Path, default=root/"docs/zeleno.pdf")
args = parser.parse_args()


def keep_listing(listing, label="", directory=""):
    # Keep the directory with the first listing and each filename with its data.
    height = 32 + 10*(len(listing.splitlines())-2) + (18 if directory else 0)
    return f"\\Needspace{{{height}pt}}\n\n{directory}{label}{listing}"


def chapter(name):
    text = (root/f"docs/{name}.md").read_text()
    if name == "api":
        text = re.sub(r"^### ", r"\\Needspace{13\\baselineskip}\n\n### ", text, flags=re.M)
    return re.sub(r"^```.+?^```$", lambda m: keep_listing(m[0]), text, flags=re.M | re.S)


def index(page, label):
    text = (examples/f"{page}.md").read_text().replace("../docs/figures/", "figures/")
    text = text.replace("\n", f" {{#{label}}}\n", 1)
    if page == "README":
        text = re.sub(r"^## ", r"\\Needspace{10\\baselineskip}\n\n## ", text, flags=re.M)
    # Page numbers make the index usable in a printed copy too.
    return re.sub(r"\]\(([\w-]+)/\)", r"](#ex-\1)" + "\u00a0" + r"(\\pageref{ex-\1})", text)


heading, intro = chapter("index").split("\n", 1)
cover, first = intro.split("\n## ", 1)
sections = [r"\part{Practical introduction}"+"\n\n"+heading+"\n\n## "+first, chapter("gf"), chapter("related"),
            r"\part{Worked calculations}"+"\n\n"+index("README","worked")]

for _, name in calculations():
    text = (examples/name/"README.md").read_text().replace("../../docs/figures/", "figures/")
    text = re.sub(r"\]\(\.\./\.\./docs/[\w-]+\.md#", "](#", text)
    text = text.replace("\n", f" {{#ex-{name}}}\n", 1)
    # Keep the contents focused on calculation titles rather than repeated subheads.
    text = re.sub(r"^## (.+)$", r"\\Needspace{7\\baselineskip}\n\n### \1 {-}", text, flags=re.M)
    # Keep data with the discussion, then give each program an unbroken listing.
    blocks = dict(listings(name))
    directory = f"Directory: `examples/{name}`.\n\n"
    for file in ("generate.py", "input.dat", "reference.dat", "example.py", "example.cpp", "reference.py"):
        if file not in blocks:
            continue
        text += "\n"+keep_listing(blocks[file], f"**{file}**\n\n", directory)+"\n"
        directory = ""
    sections.append(text)

sections.append(r"\part{Scientific and numerical reference}"+"\n\n"+chapter("spectra"))
sections.extend(chapter(name) for name in ("solvers", "diagrams", "baths", "nrg", "time", "contour", "dyson",
                                            "diagnostics", "validation", "exchange"))
sections.append(r"\part{API reference}"+"\n\n"+chapter("api"))
sections.append(index("operations","operations"))

# The web introduction also serves as the illustrated title page.
document = r"\large" + "\n\n" + cover + r"""

\clearpage
\normalsize
\begingroup
\hypersetup{linkcolor=black}
\linespread{0.96}\selectfont
\setcounter{tocdepth}{2}
\tableofcontents
\endgroup
\clearpage
\pagestyle{manual}

""" + "\n\n\\clearpage\n\n".join(sections)
document = re.sub(r"\]\(\.\./examples/([\w-]+)/\)", r"](#ex-\1)", document)
document = document.replace("(../examples/README.md)", "(#worked)").replace("(operations.md)", "(#operations)")
document = document.replace("(../examples/operations.md)", "(#operations)")
document = document.replace("(gf.md)", "(#greens-function-algebra-and-dmft)")
document = document.replace("(solvers.md)", "(#spectral-operations-for-impurity-solvers)")
document = document.replace("(diagrams.md)", "(#local-diagrams-from-spectra)")
document = document.replace("(baths.md)", "(#finite-baths-and-error-bounds)")
document = document.replace("(diagnostics.md)", "(#diagnostics-and-numerical-reliability)")
document = document.replace("(validation.md)", "(#scientific-validation)")
document = document.replace("(related.md)", "(#scientific-motivation-and-related-software)")
document = document.replace("(dyson.md)", "(#dyson-equations-and-hybridization)")
document = document.replace("(exchange.md)", "(#data-exchange)")
# Ubuntu 24.04 ships Pandoc with the older name for LaTeX listings.
help_text = subprocess.check_output(["pandoc", "--help"], text=True)
highlight = "--syntax-highlighting=idiomatic" if "--syntax-highlighting" in help_text else "--listings"
subprocess.run([
    "pandoc", "-f", "markdown+tex_math_dollars+raw_tex", "--pdf-engine=xelatex",
    "--number-sections", highlight,
    "-M", "title=Zeleno", "-M", "subtitle=User’s and Reference Manual · 0.1.0",
    "-V", "geometry:margin=23mm", "-V", "papersize:a4", "-V", "colorlinks=true",
    "-V", "linkcolor:zeleno", "-V", "urlcolor:zeleno",
    "-H", str(root/"tools/manual.tex"), "-o", str(args.output.resolve())
], cwd=root/"docs", input=document, text=True, check=True)
