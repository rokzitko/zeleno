"""Build the offline manual from the website chapters and the executed examples."""
import argparse
from pathlib import Path
import re
import subprocess

root = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser()
parser.add_argument("--output", type=Path, default=root/"docs/zeleno.pdf")
args = parser.parse_args()
sections = []
for chapter in ("index", "spectra", "nrg", "time", "contour", "dyson", "diagnostics", "exchange"):
    sections.append((root/f"docs/{chapter}.md").read_text())

for folder in sorted((root/"examples").glob("*/example.py")):
    directory = folder.parent
    text = (directory/"README.md").read_text()
    text = re.sub(r"\[([^]]+)\]\([^)]+\)", r"\1", text)
    text += f"\nDirectory: `examples/{directory.name}`.\n"
    for name, lang in [("input.dat","text"), ("example.py","python"), ("example.cpp","cpp"), ("reference.dat","text")]:
        path = directory/name
        if path.exists():
            text += f"\n**{name}**\n\n```{lang}\n{path.read_text().rstrip()}\n```\n"
    sections.append(text)

# Start the first chapter on its own page as the example list grows.
document = "\\clearpage\n\n" + "\n\n\\clearpage\n\n".join(sections)
subprocess.run([
    "pandoc", "-f", "markdown+tex_math_dollars+raw_tex", "--pdf-engine=xelatex",
    "--toc", "--toc-depth=2", "--number-sections", "--listings",
    "-M", "title=Zeleno", "-M", "subtitle=User’s and Reference Manual · 0.1.0",
    "-V", "geometry:margin=23mm", "-V", "papersize:a4", "-V", "colorlinks=true",
    "-H", str(root/"tools/manual.tex"), "-o", str(args.output.resolve())
], cwd=root/"docs", input=document, text=True, check=True)
