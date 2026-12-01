# Contributing

*This page is under construction.*

## Versions

Flan uses date-based versions, `YEAR.MONTH.N`: `2026.12.0` is the first
release of December 2026, and `2026.12.1` the next one that month. `N`
starts at 0 each month.

The version comes from git tags, so nothing in the code has to be edited
for it. Every build runs `git describe` (in `cmake/git_commit.cmake`) and
stores the result in `Version::version`. Flan prints it at startup and
saves it in the output file as `version`, next to `commit`. Builds between
releases show how far they are from the last one:

| Build | Version |
|---|---|
| Exactly on the tag `v2026.12.0` | `2026.12.0` |
| 14 commits after it | `2026.12.0-14-g4c65d33` |
| The same, with uncommitted changes | `2026.12.0-14-g4c65d33-dirty` |

The version in `project()` in `CMakeLists.txt` is only a fallback for
builds without git (a source tarball) or with no release tag, which show
it as `2026.12.0-g4c65d33`.

## Making a release

1. Set the fallback version in `project()` in `CMakeLists.txt` to the new
   version and commit it.
2. Tag that commit with an annotated tag and push it:

    ```
    git tag -a v2026.12.0 -m "Flan 2026.12.0"
    git push origin v2026.12.0
    ```

Pushing the tag runs `.github/workflows/release.yml`, which makes a GitHub
Release with notes listing the commits since the previous release.

Builds made before the tag existed keep their old version until rebuilt.
`git describe` only looks at tags in the local repository, so after
someone else tags a release, run `git fetch --tags` before building.
