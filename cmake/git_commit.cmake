# Writes the source file with the version and git commit the library is
# built from (Version::version, Version::git_commit). Run by the git_commit
# target on every build, so both describe the tree at build time, not at
# the last cmake run. configure_file only rewrites the file when its
# contents change, so an unchanged tree doesn't make anything rebuild.
#
# Versions are date based, YEAR.MONTH.N, and come from annotated git tags
# vYEAR.MONTH.N (see docs-site/docs/developer/contributing.md). Between
# tags, git describe appends the commits since the last tag and the hash,
# e.g. 2026.12.0-14-g4c65d33, and -dirty for uncommitted changes.
#
# Input variables: SOURCE_DIR (the repository), IN (git_commit.cpp.in),
# OUT (the generated file), FALLBACK_VERSION (project() VERSION, used when
# there is no git or no release tag).

execute_process(
    COMMAND git rev-parse --short HEAD
    WORKING_DIRECTORY ${SOURCE_DIR}
    OUTPUT_VARIABLE GIT_COMMIT_HASH
    OUTPUT_STRIP_TRAILING_WHITESPACE
    RESULT_VARIABLE git_result
    ERROR_QUIET
)
if(NOT git_result EQUAL 0)
    # Not a git repository (e.g. a source tarball): all we have is the
    # version written in CMakeLists.txt
    set(GIT_COMMIT_HASH "unknown")
    set(FLAN_VERSION "${FALLBACK_VERSION}")
else()
    # Mark builds from a tree with uncommitted changes to tracked files,
    # which the hash alone doesn't describe
    execute_process(
        COMMAND git diff --quiet HEAD --
        WORKING_DIRECTORY ${SOURCE_DIR}
        RESULT_VARIABLE git_dirty
        ERROR_QUIET
    )
    set(dirty_suffix "")
    if(NOT git_dirty EQUAL 0)
        set(dirty_suffix "-dirty")
    endif()
    string(APPEND GIT_COMMIT_HASH "${dirty_suffix}")

    # The newest release tag reachable from HEAD. --match keeps other tags
    # out; --long is left off so a build exactly on a tag is just the tag.
    execute_process(
        COMMAND git describe --tags --match "v[0-9]*" --dirty
        WORKING_DIRECTORY ${SOURCE_DIR}
        OUTPUT_VARIABLE FLAN_VERSION
        OUTPUT_STRIP_TRAILING_WHITESPACE
        RESULT_VARIABLE describe_result
        ERROR_QUIET
    )
    if(describe_result EQUAL 0)
        string(REGEX REPLACE "^v" "" FLAN_VERSION "${FLAN_VERSION}")
    else()
        # No release tag yet: same shape as git describe, without the
        # commit count it can't give
        set(FLAN_VERSION "${FALLBACK_VERSION}-g${GIT_COMMIT_HASH}")
    endif()
endif()

configure_file(${IN} ${OUT} @ONLY)
