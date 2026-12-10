# LISA architecture refactoring

Start with `docs/architecture_refactoring/PROGRESS.md` for current status and the authorized task. Follow the checkpoint procedure there. Record validation evidence and open issues in `VALIDATION.md` and `KNOWN_ISSUES.md`. Obtain separate authorization for each task and for scientific corrections.

## Code documentation

For new and substantially modified code in the refactoring, use NumPy-style docstrings consistent with nearby LISA code.

- Document each module's purpose and role. Document each class's responsibilities, important attributes, configuration and ownership of state.
- Document function and method purpose, arguments, return values and relevant exceptions. Use Python type hints for new interfaces. Specify scientific units, array shapes, parameter ordering and conventions where relevant.
- Explain nontrivial mathematical definitions, assumptions, normalization and relevant scientific references. Document mutable state, caching, side effects and process ownership where applicable.
- Use inline comments to explain non-obvious decisions. Describe the behavior or regression each test checks.
- Review documentation as part of each task's acceptance. Keep it accurate and proportionate as behavior changes. Limit edits to code in scope.
