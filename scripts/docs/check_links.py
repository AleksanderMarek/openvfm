"""Every relative link and #anchor in the tracked Markdown files must lead somewhere.

    python3 scripts/docs/check_links.py

Anchors are those which GitHub makes of headings, and `id` or `name` in HTML. Links with an
address (https:...) are not followed. Needs no packages.
"""

import re
import subprocess
import sys
from pathlib import Path
from urllib.parse import unquote

ROOT = Path(__file__).resolve().parents[2]
# Pages which a script fills in and writes elsewhere: their links count from there.
WRITTEN_TO = {"scripts/demonstrator/template.md": "docs/demonstrator.md"}
# Code first, so that nothing inside it counts as a link or a heading.
CODE = re.compile(r"(?s:^[ \t]*(```|~~~).*?^[ \t]*\1)|(`+)[^\n]*?\2", re.M)
LINK = re.compile(r"\]\(\s*<?([^)\s>]+)>?(?:\s+\"[^\"]*\")?\s*\)|<(?:img|a)\s[^>]*?(?:src|href)=\"([^\"]+)\"")  # fmt: skip


def anchors(text: str) -> set[str]:
    """As GitHub makes them: lower case, no punctuation, - for a space, -1 for a repeat."""
    text = re.sub(r"(?s:^[ \t]*(```|~~~).*?^[ \t]*\1)", "", text, flags=re.M)
    found = set(re.findall(r"<[^>]+\s(?:id|name)=\"([^\"]+)\"", text))
    for title in re.findall(r"^#{1,6}\s+(.+?)\s*#*$", text, re.M):
        title = re.sub(r"!?\[([^\]]*)\]\([^)]*\)", r"\1", title)
        name = re.sub(r"[^\w\- ]", "", title.lower()).replace(" ", "-")
        count, unique = 0, name
        while unique in found:
            count += 1
            unique = f"{name}-{count}"
        found.add(unique)
    return found


def problems(root: Path, files: list[str], tracked: set[str]) -> list[str]:
    """`tracked` has all files of the repository and their folders."""
    known: dict[Path, set[str]] = {}
    found = []
    for name in files:
        text = CODE.sub(lambda m: "\n" * m[0].count("\n"), (root / name).read_text())
        path = root / WRITTEN_TO.get(name, name)
        for match in LINK.finditer(text):
            link = unquote(match[1] or match[2])
            if re.match(r"[a-zA-Z][a-zA-Z0-9+.-]*:|//", link):
                continue
            place = f"{name}:{text.count(chr(10), 0, match.start()) + 1}: {link}"
            file, _, anchor = link.partition("#")
            target = (path.parent / file).resolve() if file else path
            try:
                inside = target.relative_to(root).as_posix()
            except ValueError:
                found.append(f"{place} leaves the repository")
                continue
            if inside not in tracked:
                found.append(f"{place} is not a tracked file")
            elif anchor and target.suffix == ".md":
                if target not in known:
                    known[target] = anchors(target.read_text())
                if anchor not in known[target]:
                    found.append(f"{place} has no such section")
    return found


def main() -> None:
    listed = subprocess.run(
        ["git", "ls-files"], cwd=ROOT, check=True, capture_output=True, text=True
    ).stdout.splitlines()
    listed = [name for name in listed if (ROOT / name).exists()]
    folders = {parent.as_posix() for name in listed for parent in Path(name).parents}
    files = [name for name in listed if name.endswith(".md")]
    found = problems(ROOT, files, folders | set(listed))
    print("\n".join(found) or f"{len(files)} files: every link leads somewhere")
    sys.exit(bool(found))


if __name__ == "__main__":
    main()
