"""Extracts numeric tokens from the section .tex files and checks each appears in numbers.md.
A token with d decimals also matches a numbers.md value with more decimals that rounds to it.
Ignored: comments, equation/align environments, \\cite \\ref \\label \\url \\includegraphics, tabular column specs, tokens glued to letters (SNU21, log2, L0)."""
import re, sys
from pathlib import Path
from decimal import Decimal, ROUND_HALF_UP, ROUND_DOWN
H = Path(__file__).parent
md = (H / "numbers.md").read_text()
NUM = re.compile(r"(?<![A-Za-z0-9_.\\])\d[\d,]*(?:\.\d+)?")
def norm(t): return t.rstrip(",").replace(",", "")
mdtok = {norm(t) for t in NUM.findall(md)} | {norm(t) for t in re.findall(r"\d[\d,]*(?:\.\d+)?", md)}
mddec = [Decimal(t) for t in mdtok if re.fullmatch(r"\d+(\.\d+)?", t)]
def ok(t):
    if t in mdtok: return True
    d = len(t.split(".")[1]) if "." in t else 0
    q = Decimal(1).scaleb(-d); v = Decimal(t)
    return any(x != x.quantize(q) and (x.quantize(q, ROUND_HALF_UP) == v or x.quantize(q, ROUND_DOWN) == v) for x in mddec)
bad = []; total = 0
for f in sorted((H / "sections").glob("*.tex")):
    s = f.read_text()
    s = re.sub(r"(?m)(?<!\\)%.*$", "", s)
    s = re.sub(r"\\begin\{(equation|align)\*?\}.*?\\end\{\1\*?\}", "", s, flags=re.S)
    s = re.sub(r"\\(cite|ref|label|url|includegraphics)(\[[^\]]*\])?\{[^}]*\}", "", s)
    s = re.sub(r"\\begin\{(tabular|subfigure)\}(\[[^\]]*\])?\{[^}]*\}", "", s)
    s = re.sub(r"\\begin\{subfigure\}\[[^\]]*\]\{[^}]*\}", "", s)
    s = s.replace("BMCS 4480", "").replace("COMS 4762", "")  # course numbers
    s = re.sub(r"\\subsection\{[^}]*\}|\\section\{[^}]*\}", "", s)
    for t in NUM.findall(s):
        t = norm(t); total += 1
        if not ok(t): bad.append((f.name, t))
print(f"{total} numeric tokens checked, {len(bad)} unmatched")
for b in bad: print("UNMATCHED", *b)
sys.exit(1 if bad else 0)
