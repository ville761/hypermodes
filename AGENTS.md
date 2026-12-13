# Project Guidelines

## Git Commits
- **Atomic commits only**: keep one logical change per commit. Never bundle unrelated bug fixes, build configuration changes, refactors, optimizations, or documentation updates into a single commit.
- **Commit at milestone boundaries**: verify and commit (or offer to commit) each logical change before starting the next task.
- **Split mixed changes**: if multiple logical changes already exist in the working tree, inspect `git diff` and split them into separate commits using selective file staging or hunk-level staging (`git add -p`).
- **Build-clean history**: every commit should compile cleanly and pass relevant checks on its own.
- **Keep artifacts out of Git**: never commit compiled artifacts (`*.o`, `*.mod`, `*.a`, executables) or temporary test output.
