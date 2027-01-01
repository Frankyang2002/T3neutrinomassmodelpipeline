# Root output reset

The previous root output directory was removed on request, including
historical saved tensors, native exports, scripts and generated config
caches. The 129 original files from the packaging checkout are preserved
in the optional T3_Previous_Output.zip inside the release ZIP. They are
not installed. No physics implementation outside output was modified.
Historic validation commands that consume those archived artifacts may
fail or require regenerating/restoring their inputs. This is intentional,
not a new certification or a claim that all old tests pass.

The root output directory is recreated by normal calculation workflows.
All root output-specific ignore rules were removed from .gitignore; new
JSON, CSV, NPZ, WXF, Wolfram and other ordinary files may be committed to
Git. Unrelated global cache/development exclusions remain. Reports/output
has not been changed in this release.

The previous cache-migration seed installation has been retired. The
optional explicit --clear-output flag of the cumulative installer backs up
the actual local output files (and any old legacy runtime config paths)
before deleting them. Specify --output-backup with a new ZIP path outside
the checkout; preview without --apply, then run with --apply. If the
backup already exists or the local output contains a symlink or nested
repository, the reset refuses to proceed. Other source replacements
retain their normal exact-source conflict checks. Without this flag the
installer does not delete newly generated results.

Example (PowerShell, from the checkout root):

    python -B "$dest\apply_lagrangian_cleanup.py" --repo . --clear-output --output-backup "$env:USERPROFILE\Downloads\T3_Local_Output_Backup.zip"
    python -B "$dest\apply_lagrangian_cleanup.py" --repo . --clear-output --output-backup "$env:USERPROFILE\Downloads\T3_Local_Output_Backup.zip" --apply

Normal regeneration example:

    python -B solve.py --uv-demo A_-4 --general-quartics --compare --out output/demo

Git does not synchronise local files automatically: commit and push
generated outputs manually if desired. No GitHub changes are performed by
the installer. Avoid committing secrets or oversized files.
