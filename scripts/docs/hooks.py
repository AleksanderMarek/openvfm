"""MkDocs hooks: which pages the site has, and where their links lead.

Nothing is copied into the repository. `docs/` is the source of the site; the front page is
`README.md`, and the API reference comes from `api.py`. Folders of `docs/` and pages
at its top are listed as they are found, so files may move without a change here.
"""

import posixpath
import re
import subprocess
import sys
from pathlib import Path

from mkdocs.structure.files import File

sys.path.insert(0, str(Path(__file__).parent))
import api  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
DOCS = ROOT / "docs"
GITHUB = "https://github.com/AleksanderMarek/vfm_rust"

# Pages for agents, relative to docs/.
LEFT_OUT = ("agents/",)
# Pages of the site which are elsewhere in the repository.
FROM_OUTSIDE = {
    "index.md": "README.md",
    "python.md": "python/README.md",
    "glossary.md": "GLOSSARY.md",
}
# The navigation starts with these, then other pages at the top of docs/, then folders.
FIRST = [
    {"Introduction": "index.md"},
    "setup.md",
    "usage.md",
    {"Python package": "python.md"},
    {"Python API": "api.md"},
    {"Glossary": "glossary.md"},
    "conventions.md",
    "data-preparation.md",
    "yld2000-demonstration.md",
    "demonstrator.md",
    "architecture.md",
]
FOLDERS = ["open-problems", "lessons", "literature"]  # in this order, others after them
# Other folders go by their name.
TITLES = {"adr": "Decisions", "open-problems": "Open problems"}


def _left_out(path):
    return any(
        path == name or (name.endswith("/") and path.startswith(name))
        for name in LEFT_OUT
    )


def _pages(folder):
    """The pages of a folder, its README first."""
    pages = sorted(folder.glob("*.md"), key=lambda p: (p.name != "README.md", p.name))
    paths = [p.relative_to(DOCS).as_posix() for p in pages]
    return [p for p in paths if not _left_out(p)]


def on_config(config):
    named = {p for p in FIRST if isinstance(p, str)}
    folders = sorted(
        (f for f in DOCS.iterdir() if f.is_dir()),
        key=lambda f: (
            FOLDERS.index(f.name) if f.name in FOLDERS else len(FOLDERS),
            f.name,
        ),
    )
    config.nav = [
        *FIRST,
        *(p for p in _pages(DOCS) if p not in named),
        *(
            {TITLES.get(f.name, f.name.capitalize()): _pages(f)}
            for f in folders
            if _pages(f)
        ),
    ]
    return config


def on_files(files, config):
    for file in list(files):
        if _left_out(file.src_uri):
            files.remove(file)
    for name, source in FROM_OUTSIDE.items():
        text = (ROOT / source).read_text(encoding="utf-8")
        files.append(File.generated(config, name, content=text))
    files.append(File.generated(config, "api.md", content=api.page()))

    global _site_of, _tracked
    # From the path in the repository to the path in the site.
    _site_of = {source: name for name, source in FROM_OUTSIDE.items()}
    for file in files:
        if file.src_uri not in FROM_OUTSIDE and (DOCS / file.src_uri).is_file():
            _site_of[f"docs/{file.src_uri}"] = file.src_uri
    listed = subprocess.run(
        ["git", "ls-files"], cwd=ROOT, check=True, capture_output=True, text=True
    ).stdout.split("\n")
    _tracked = {path for path in listed if path}
    _tracked |= {str(parent) for path in listed for parent in Path(path).parents}
    return files


# Code first, so that nothing inside it counts as a link.
_LINK = re.compile(
    r"(?s:^[ \t]*```.*?^[ \t]*```)|`[^`\n]*`|\]\((?P<target>[^)\s]+)\)", re.M
)


def _relink(match, source, page):
    target = match["target"]
    if target is None or re.match(r"[a-z]+:|#|/", target):
        return match[0]
    path, hash_, anchor = target.partition("#")
    path = posixpath.normpath(posixpath.join(posixpath.dirname(source), path))
    if (readme := f"{path}/README.md") in _site_of:
        path = readme
    if path in _site_of:
        new = posixpath.relpath(_site_of[path], posixpath.dirname(page) or ".")
    elif path in _tracked:
        kind = "tree" if (ROOT / path).is_dir() else "blob"
        new = f"{GITHUB}/{kind}/master/{path}"
    else:
        return match[0]  # broken: `mkdocs build --strict` reports it
    return f"]({new}{hash_}{anchor})"


def _as_on_github(markdown):
    """Two things which GitHub reads and Python-Markdown does not: list contents indented
    by 2 or 3 spaces instead of 4, and a code block left open at the end."""
    out, in_list, fence, shift = [], False, False, 0
    blank = paragraphs = False
    for line in markdown.split("\n"):
        spaces = len(line) - len(line.lstrip(" "))
        if not fence:
            if re.match(r" {0,3}(?:[-*+]|\d+\.) ", line):
                in_list, shift = True, 4 - spaces if spaces >= 2 else 0
            elif line and not spaces:
                in_list, shift = False, 0
            elif in_list and spaces in (2, 3):
                shift = 4 - spaces
        # Without a blank line, an item after a second paragraph would join it.
        if (
            not fence
            and not spaces
            and re.match(r"(?:[-*+]|\d+\.) ", line)
            and paragraphs
        ):
            out.append("")
        if not line:
            blank = in_list
        else:
            paragraphs = in_list and spaces > 0 and (paragraphs or blank)
            blank = False
        out.append(" " * shift + line if line else line)
        if line.lstrip().startswith("```"):
            fence = not fence
    if fence:
        out.append("```")
    return "\n".join(out)


def on_page_markdown(markdown, page, config, files):
    name = page.file.src_uri
    if name == "api.md":
        return markdown
    source = FROM_OUTSIDE.get(name, f"docs/{name}")
    markdown = _as_on_github(markdown)
    return _LINK.sub(lambda match: _relink(match, source, name), markdown)
