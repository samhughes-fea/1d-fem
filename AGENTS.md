<!-- guidelines:start (shared development standard 0.2.1; edit it there, not here) -->
## Shared rules

These rules hold in every tool repository. The full standard, with the reason
for each rule, is in the [development guidelines](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards). The rules under
"Hard rules" below this block are this repository's own.

1. **Read before changing.** `AGENTS.md`, `SCOPE.md`, then the plan doc, if the
   repository has one (its `AGENTS.md` names it).
2. **Work through pull requests.** `main` is protected. One concern per pull
   request; the title is a Conventional Commit ([commits](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/commits.md)) and
   becomes the squash commit.
3. **Keep the plan doc current.** Update its status in the same pull request as
   the work, so anyone can resume from the repository alone.
4. **No private data.** Never commit confidential inputs; never name a private
   project ([data-and-security](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/data-and-security.md)).
5. **Generic source.** `src/` and `tests/` never name or special-case a downstream
   project.
6. **Deprecate before removing** ([api-stability](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/api-stability.md)).
7. **Golden numbers move only on purpose**, with the `golden-change` label and the
   reason in the changelog ([testing](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/testing.md#golden-numbers)).
8. **Never remove `needs-decision`.** Only the maintainer settles a decision.
   Record a lasting one in `docs/decisions/`.
9. **Releases follow the workflow.** Agents prepare release pull requests; merging
   one is the release ([releasing](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/releasing.md)). Never push or move a tag.
10. **Label everything**: one type, its areas, any flag, using only labels
    that exist; never create one ([labels](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/labels.md)).
11. **Example figures are committed** and embedded in the example README; commit a
    regenerated PNG only when the example's subject changed
    ([documentation](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#figures)).
12. **Re-run only what failed.** After a failing check, re-run that check while
    fixing it; run everything again before asking for review.
13. **Commit as the owner.** Set git's author to the repository owner and add no
    co-author trailer, session link or generated-by line
    ([commits](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/commits.md#authorship)).
14. **Log a bug when you find it.** Before fixing a defect, add its entry to the
    D manual's bug log: next ID, status **Open**, symptom, evidence, issue. The
    fixing pull request carries the `bug` label, adds a test that fails before
    the fix, and moves the entry to **Fixed** with its verification and PR; the
    `conventional / bug-log` check fails a `bug` pull request that leaves the
    bug log unchanged ([documentation](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#bug-and-feature-logs)).
15. **Open an issue first.** Every pull request answers an issue: open it (with
    the issue form) before the work if none exists, and put `Closes #N`, or
    `Refs #N` for part of the work, in the pull request body. The
    `conventional / issue` check fails a body that links no issue; only
    Dependabot's and the sync's pull requests are exempt
    ([workflow](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/workflow.md#1-issue)).
<!-- guidelines:end -->

Read this before changing the repository. It applies to people and to coding
agents alike. [SCOPE.md](SCOPE.md) says what belongs here;
the [development manual](docs/d/index.md) lists this repository's
own conventions; [CONTRIBUTING.md](CONTRIBUTING.md) lists the checks.

## Hard rules

These are this repository's own rules, numbered on from the shared ones above.

16. **Along the span only.** Section properties come from the section provider
    (`onedfem.sections`, anisotropic-section-model by default) and laminates from
    laminate-constitutive-model; 1d-fem does not compute a cross-section's
    stiffness itself.
17. **Imports point down.** 1d-fem may import ASM, LCM and (optionally) the
    geometry kernel; none of them imports 1d-fem.
18. **The section contract** (`SECTION_API`) is agreed with ASM; a change to it is
    a new contract version in both repositories.
19. **Axis and strain order.** 1d-fem keeps its own axis and strain order
    internally ([NODAL_DOF_LAYOUT](docs/u/U9_nodal_dof_layout.md),
    [SECTION_STIFFNESS_ORDER](docs/u/U10_section_stiffness_order.md)) and
    converts at its boundaries, for example to BeamDyn order.
20. **Weak-form assembly.** Element matrices follow
    [API_STANDARDS](docs/d/D2_api_standards.md) and their docstrings
    [FORMULATION_DOCSTRING_STANDARDS](docs/d/D3_formulation_docstrings.md).

## Working conventions

- Commit scopes are listed in [pr-title.yml](.github/workflows/pr-title.yml) (set in the
  guidelines' `repos.yml`); `area:` labels are its scopes there, with their descriptions.
- Run the checks in [CONTRIBUTING.md](CONTRIBUTING.md) before pushing.
- Tests follow [TESTING_STANDARDS](docs/d/D4_testing.md) on top
  of the shared [testing](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/testing.md) standard.
- The changelog is [docs/CHANGELOG.md](docs/CHANGELOG.md).
