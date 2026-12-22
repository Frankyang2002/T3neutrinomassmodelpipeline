#!/usr/bin/env python3
"""Preview or archive the blocked A(-4) diagnostics."""

if __package__:
    from .ArchiveT3Outputs import main as archive_main
else:
    from tools.ArchiveT3Outputs import main as archive_main


def main() -> int:
    return archive_main('a4-diagnostics')


if __name__ == '__main__':
    raise SystemExit(main())
