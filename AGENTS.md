# LISA architecture refactoring

Start with `docs/architecture_refactoring/PROGRESS.md` for current status and the authorized task. Follow the checkpoint procedure there. Record validation evidence and open issues in `VALIDATION.md` and `KNOWN_ISSUES.md`. Obtain separate authorization for each task and for scientific corrections.

## Code documentation

For new and substantially modified code in the refactoring, use NumPy-style docstrings consistent with nearby LISA code.

- Document each module's purpose and role. Document each class's responsibilities, important attributes, configuration and ownership of state.
- Document function and method purpose, arguments, return values and relevant exceptions. Use Python type hints for new interfaces. Specify scientific units, array shapes, parameter ordering and conventions where relevant.
- Explain nontrivial mathematical definitions, assumptions, normalization and relevant scientific references. Document mutable state, caching, side effects and process ownership where applicable.
- Use inline comments to explain non-obvious decisions. Describe the behavior or regression each test checks.
- Review documentation as part of each task's acceptance. Keep it accurate and proportionate as behavior changes. Limit edits to code in scope.

## Historical tests

Treat historical tests as evidence of earlier behavior. Establish the intended current contract before using a failure to classify a defect or justify a repair.

- Check whether the functionality is supported, useful and relevant, and whether the original expectation still holds. Identify obsolete interfaces and superseded architecture. Consider whether the component will be retained, substantially changed or replaced.
- Check existing coverage and weigh the value of the test against the effort to maintain it. Keeping, repairing, replacing, retiring and deferring a test are all valid when justified. Preserve useful assertions and record the reason for the disposition. Compatibility with an obsolete interface requires a supported use case of its own.
- Prioritize scientific and statistical correctness, current public interfaces, configuration resolution, data ingestion, parameter metadata and state isolation. Prefer a smaller suite with meaningful assertions over duplicative or obsolete coverage.
