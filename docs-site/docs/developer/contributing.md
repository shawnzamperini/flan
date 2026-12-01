# Contributing

*This page is under construction.*

## Versions

Flan uses date-based versions, `YEAR.MONTH.N`: `2026.12.0` is the first
release of December 2026, and `2026.12.1` the next one that month. `N`
starts at 0 each month. The month has no leading zero (`2027.1.0`).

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

From a clean `main`, run

```
./release.sh
```

It fetches the tags from GitHub, picks the next version for the current
month, sets it as the fallback version in `project()` in `CMakeLists.txt`,
commits that, and makes the annotated tag. It doesn't push; it prints the
command to, e.g.

```
git push origin main v2026.12.1
```

`./release.sh --dry-run` prints the version it would make and changes
nothing.

Pushing the tag runs `.github/workflows/release.yml`, which makes a GitHub
Release with notes listing the commits since the previous release.

Builds made before the tag existed keep their old version until rebuilt.
`git describe` only looks at tags in the local repository, so after
someone else tags a release, run `git fetch --tags` before building.
