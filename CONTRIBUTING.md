# Contributing

This repository is maintained as an internal research analysis project.

## Repository Scope

- Commit code, lightweight documentation, and project configuration files.
- Do not commit raw data, derived methylation matrices, result tables, figures, logs, or local cache files.
- Keep generated outputs in `03_derived/` and `04_results/`; those folders are represented in git by README files only.

## Workflow

1. Update scripts or documentation locally.
2. Check `git status` before committing.
3. Confirm that no data or generated outputs are staged.
4. Use short, descriptive commit messages.
5. Push to the agreed remote for collaboration.

## Pipeline Changes

- Keep `R/00_project_paths_config_v5.R` as the single place for project path configuration.
- Prefer adding new versioned scripts only when the analysis behavior changes meaningfully.
- Update `README.md` and `CHANGELOG.md` when pipeline entry points or major outputs change.
