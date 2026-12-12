"""Check that GitHub passes each Markdown formula intact to its math renderer."""
from difflib import SequenceMatcher
from html import unescape
import json
from pathlib import Path
import re
import subprocess

root = Path(__file__).resolve().parents[1]
paths = subprocess.check_output(["git", "ls-files", "-z", "*.md"], cwd=root, text=True)
pages, formulas, locations = [], [], []
for path in paths.rstrip("\0").split("\0"):
    text = (root/path).read_text()
    pages.append(text)
    # Skip fenced programs and code spans, including shell variables.
    for m in re.finditer(r"```.*?```|`[^`\n]*`|(\$\$.*?\$\$|\$[^$\n]+\$)", text, re.S):
        if m[1]:
            formulas.append(re.sub(r"(?m)^[ \t]+", "", m[1]))
            line = text.count("\n", 0, m.start()) + 1
            locations.append(f"{path}:{line}")

# One preview request for the tracked Markdown, with a block break between files.
payload = {"mode": "gfm", "text": "\n\n---\n\n".join(pages)}
html = subprocess.check_output(["gh", "api", "markdown", "--input", "-"], cwd=root,
                               input=json.dumps(payload), text=True)
# GitHub escapes inline angle brackets both in the math payload and in HTML.
rendered = [unescape(unescape(s)) for s in re.findall(
    r"<math-renderer\b[^>]*>(.*?)</math-renderer>", html, re.S)]
if formulas != rendered:
    for action, i, j, a, b in SequenceMatcher(None, formulas, rendered, autojunk=False).get_opcodes():
        if action != "equal":
            where = locations[i] if i < len(locations) else "end of Markdown"
            print(f"{where}: expected {formulas[i:j]!r}, GitHub returned {rendered[a:b]!r}")
    raise SystemExit("GitHub changed or missed Markdown math")
print(f"GitHub preserved {len(formulas)} formulas across {len(pages)} Markdown files")
