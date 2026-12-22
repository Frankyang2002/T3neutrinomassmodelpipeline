"""Invoke the installed LaTeX compiler and manage its generated auxiliaries."""
from __future__ import annotations
import os
import shutil
import subprocess
import sys
from pathlib import Path

def compile_latex_document(tex_path: Path) -> None:
    """Compile a generated LaTeX report using latexmk or pdflatex."""

    latexmk = shutil.which("latexmk")
    pdflatex = shutil.which("pdflatex")

    # MiKTeX's latexmk wrapper requires Perl.  On Windows, if Perl is not
    # installed, calling latexmk only produces a noisy failure before we fall
    # back to pdflatex anyway.  Skip latexmk in that situation.
    if os.name == "nt" and shutil.which("perl") is None:
        latexmk = None

    if latexmk is None and pdflatex is None:
        print(
            "latexmk and pdflatex were not found; the .tex file was generated "
            "but not compiled."
        )
        return

    outputs: list[str] = []
    compilation_succeeded = False

    tex_path.with_suffix(".pdf").unlink(missing_ok=True)

    if latexmk is not None:
        latexmk_result = subprocess.run(
            [
                latexmk,
                "-pdf",
                "-interaction=nonstopmode",
                "-halt-on-error",
                tex_path.name,
            ],
            cwd=tex_path.parent,
            capture_output=True,
            text=True,
            check=False,
        )
        outputs.extend(
            [
                "--- latexmk output ---",
                latexmk_result.stdout,
                latexmk_result.stderr,
            ]
        )
        compilation_succeeded = latexmk_result.returncode == 0

        if not compilation_succeeded and pdflatex is not None:
            print(
                "latexmk failed; falling back to pdflatex."
            )

    if not compilation_succeeded and pdflatex is not None:
        compilation_succeeded = True

        for pass_number in (1, 2):
            pdflatex_result = subprocess.run(
                [
                    pdflatex,
                    "-interaction=nonstopmode",
                    "-halt-on-error",
                    tex_path.name,
                ],
                cwd=tex_path.parent,
                capture_output=True,
                text=True,
                check=False,
            )
            outputs.extend(
                [
                    f"--- pdflatex pass {pass_number} output ---",
                    pdflatex_result.stdout,
                    pdflatex_result.stderr,
                ]
            )

            if pdflatex_result.returncode != 0:
                compilation_succeeded = False
                break

    if not compilation_succeeded:
        log_path = tex_path.with_suffix(".compile.log")

        log_path.write_text(
            "\n".join(outputs),
            encoding="utf-8",
        )

        print(
            f"LaTeX compilation failed. See:\n{log_path}",
            file=sys.stderr,
        )

        return

    tex_path.with_suffix(".compile.log").unlink(
        missing_ok=True
    )

    # Remove auxiliary LaTeX files.
    for suffix in (
        ".aux",
        ".log",
        ".out",
        ".fls",
        ".fdb_latexmk",
        ".synctex.gz",
    ):
        tex_path.with_suffix(suffix).unlink(
            missing_ok=True
        )

    print(
        f"Compiled PDF:\n"
        f"{tex_path.with_suffix('.pdf')}"
    )

