"""Read the explicitly included native matching source tree for audits.

The executable Wolfram entry points remain the authority. Source inclusion
markers correspond to real Get calls and permit existing source instrumentation
to reconstruct the same ordered program. Never evaluate arbitrary input.
"""
from pathlib import Path
from hashlib import sha256
import re

_INCLUDE = re.compile(r'^Get\[FileNameJoin\[.*?\]\]; \(\* T3_INCLUDE ([^*]+?) \*\)[ \t]*\n', re.M)

def matching_source(path: Path | str, *, _seen=()) -> str:
    path = Path(path).resolve()
    if path in _seen:
        raise ValueError(f"Cyclic native matching include: {path}")
    source = path.read_text(encoding="utf-8-sig")
    return _INCLUDE.sub(lambda m: matching_source(path.parent / m.group(1), _seen=(*_seen, path)), source)

def matching_source_digest(path: Path | str) -> str:
    path = Path(path)
    source = path.read_bytes()
    if b"T3_INCLUDE " not in source:
        return sha256(source).hexdigest()
    # Include the driver, ordered file names and exact bytes. A changed
    # fragment invalidates the previous result even if the dispatcher did not change.
    import os
    h = sha256(b"T3_MATCHING_INCLUDE_TREE_V1\0")
    for file in matching_source_files(path):
        relative = os.path.relpath(file, path.resolve().parent).replace(os.sep, "/")
        h.update(relative.encode("utf-8") + b"\0")
        h.update(sha256(file.read_bytes()).digest())
    return h.hexdigest()


def matching_source_files(path: Path | str, *, _seen=()) -> tuple[Path, ...]:
    """List explicitly included files in executable order for evidence archives."""
    path = Path(path).resolve()
    if path in _seen:
        raise ValueError(f"Cyclic native matching include: {path}")
    source = path.read_text(encoding="utf-8-sig")
    files = [path]
    for m in _INCLUDE.finditer(source):
        files.extend(matching_source_files(path.parent / m.group(1), _seen=(*_seen, path)))
    return tuple(dict.fromkeys(files))
