#!/usr/bin/env python3
"""
build_guides.py -- build the PDF guides from the Markdown sources in docs/.

    docs/INSTALL.md     -> docs/aimshalf_installation_guide.pdf
    docs/USER_GUIDE.md  -> docs/aimshalf_user_guide.pdf

The Markdown files are the source: edit them, then run (no arguments)

    python docs/build_guides.py

Needs:  pip install -e ".[docs]"      (markdown + weasyprint)

Each .md starts with a '# title' line and italic lines ('*...*') that become the
cover page; the version in the 'Version X.Y.Z' line is checked against
aimshalf.__version__.
"""
import datetime
import html
import re
import sys
from pathlib import Path

DOCS = Path(__file__).resolve().parent
ROOT = DOCS.parent
GUIDES = [
    ("INSTALL.md", "aimshalf_installation_guide.pdf", "Installation Guide"),
    ("USER_GUIDE.md", "aimshalf_user_guide.pdf", "User Guide"),
]
# links between the guides point to the .md files; in the PDFs they point to the PDFs
LINK_MAP = {md: pdf for md, pdf, _ in GUIDES}

CSS = """
@page {
  size: A4; margin: 22mm 18mm 20mm 18mm;
  @top-left { content: "aimshalf %(version)s"; font: 8.5pt sans-serif; color: #666; }
  @top-right { content: "%(short)s"; font: 8.5pt sans-serif; color: #666; }
  @bottom-center { content: counter(page); font: 8.5pt sans-serif; color: #666; }
}
@page :first { @top-left { content: none; } @top-right { content: none; }
               @bottom-center { content: none; } }
html { font-size: 10pt; }
body { font-family: "DejaVu Sans", "Liberation Sans", Arial, sans-serif; color: #1a1a1a;
       line-height: 1.45; }
.cover { page-break-after: always; padding-top: 70mm; }
.cover .name { font-size: 34pt; font-weight: bold; color: #1f3a5f; margin: 0; }
.cover .title { font-size: 22pt; color: #1f3a5f; margin: 6pt 0 18pt 0; }
.cover p { font-size: 11pt; margin: 4pt 0; color: #333; }
.cover .date { margin-top: 24pt; color: #666; }
.toc { page-break-after: always; }
.toc h2 { border: none; }
.toc ul { list-style: none; padding-left: 0; margin: 0; }
.toc ul ul { padding-left: 14pt; }
.toc li { margin: 3pt 0; }
.toc a { color: #1a1a1a; text-decoration: none; }
.toc a::after { content: leader('.') target-counter(attr(href), page); }
h2 { font-size: 14pt; color: #1f3a5f; border-bottom: 1.5px solid #b9c7d8;
     padding-bottom: 2pt; margin-top: 20pt; page-break-after: avoid; }
h3 { font-size: 11.5pt; color: #1f3a5f; margin-top: 14pt; page-break-after: avoid; }
p, li { orphans: 3; widows: 3; }
code { font-family: "DejaVu Sans Mono", "Liberation Mono", monospace; font-size: 8.8pt;
       background: #f1f3f6; padding: 0 2pt; border-radius: 2pt; }
pre { background: #f1f3f6; border-left: 3px solid #b9c7d8; padding: 6pt 8pt;
      font-size: 8.6pt; line-height: 1.35; white-space: pre-wrap; page-break-inside: avoid; }
pre code { background: none; padding: 0; font-size: inherit; }
table { border-collapse: collapse; width: 100%%; margin: 8pt 0; font-size: 9pt;
        page-break-inside: avoid; }
th { background: #e4eaf2; text-align: left; }
th, td { border: 1px solid #c9d3df; padding: 3pt 5pt; vertical-align: top; }
blockquote { margin: 8pt 0; padding: 5pt 10pt; background: #f7f4e8;
             border-left: 3px solid #d9c27a; page-break-inside: avoid; }
blockquote p { margin: 2pt 0; }
a { color: #1f5fa8; }
"""


def package_version():
    m = re.search(r'__version__\s*=\s*"([^"]+)"',
                  (ROOT / "aimshalf" / "__init__.py").read_text(encoding="utf-8"))
    return m.group(1) if m else "?"


def split_front(text):
    """('# title' text, [italic cover lines], body) of a guide."""
    lines = text.splitlines()
    title, cover, i = "", [], 0
    while i < len(lines) and not lines[i].startswith("## "):
        ln = lines[i].strip()
        if ln.startswith("# "):
            title = ln[2:].strip()
        elif ln.startswith("*") and ln.endswith("*"):
            cover.append(ln.strip("*").strip())
        i += 1
    return title, cover, "\n".join(lines[i:])


def build(md_name, pdf_name, short, version, md_lib, HTML):
    text = (DOCS / md_name).read_text(encoding="utf-8")
    title, cover, body = split_front(text)
    for ln in cover:
        m = re.search(r"Version (\S+)", ln)
        if m and m.group(1) != version:
            print(f"WARNING: {md_name} says version {m.group(1)}, "
                  f"aimshalf is {version}: update the .md", file=sys.stderr)

    md = md_lib.Markdown(extensions=["tables", "fenced_code", "toc", "sane_lists"],
                         extension_configs={"toc": {"toc_depth": "2-3"}})
    body_html = md.convert(body)
    toc_html = md.toc
    for src, dst in LINK_MAP.items():
        body_html = body_html.replace(f'href="{src}"', f'href="{dst}"')

    name, _, rest = title.partition("—")
    cover_html = "".join(f"<p>{md_lib.markdown(ln)[3:-4]}</p>" for ln in cover)
    for src, dst in LINK_MAP.items():
        cover_html = cover_html.replace(f'href="{src}"', f'href="{dst}"')
    month = datetime.date.today().strftime("%B %Y")
    page = f"""<!DOCTYPE html><html><head><meta charset="utf-8">
<title>{html.escape(title)}</title><style>{CSS % {"version": version, "short": short}}</style>
</head><body>
<div class="cover"><p class="name">{html.escape(name.strip())}</p>
<p class="title">{html.escape(rest.strip() or short)}</p>{cover_html}
<p class="date">Built {month}</p></div>
<div class="toc"><h2>Contents</h2>{toc_html}</div>
{body_html}
</body></html>"""
    out = DOCS / pdf_name
    HTML(string=page, base_url=str(DOCS)).write_pdf(out)
    print(f"written: {out.relative_to(ROOT)}")


def main():
    try:
        import markdown
        from weasyprint import HTML
    except ImportError as exc:
        sys.exit(f"{exc}\nInstall the documentation tools first:  pip install -e \".[docs]\"")
    version = package_version()
    for md_name, pdf_name, short in GUIDES:
        build(md_name, pdf_name, short, version, markdown, HTML)


if __name__ == "__main__":
    main()
