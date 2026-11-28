"""Verify archived text sources across Git checkout line endings."""

from hashlib import sha256


def text_sha256_matches(data: bytes, expected: str | None) -> bool:
    """Match the raw, LF, or CRLF SHA-256 of the same text bytes."""
    if sha256(data).hexdigest() == expected:
        return True
    lf = data.replace(b'\r\n', b'\n')
    crlf = lf.replace(b'\n', b'\r\n')
    return any(
        sha256(candidate).hexdigest() == expected
        for candidate in (lf, crlf)
        if candidate != data
    )
