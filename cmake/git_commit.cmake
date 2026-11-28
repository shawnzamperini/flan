# Writes the source file with the git commit the library is built from
# (Version::git_commit). Run by the git_commit target on every build, so
# the commit is the one at build time, not at the last cmake run.
# configure_file only rewrites the file when its contents change, so an
# unchanged commit doesn't make anything rebuild.
#
# Input variables: SOURCE_DIR (the repository), IN (git_commit.cpp.in),
# OUT (the generated file).

execute_process(
    COMMAND git rev-parse --short HEAD
    WORKING_DIRECTORY ${SOURCE_DIR}
    OUTPUT_VARIABLE GIT_COMMIT_HASH
    OUTPUT_STRIP_TRAILING_WHITESPACE
    RESULT_VARIABLE git_result
    ERROR_QUIET
)
if(NOT git_result EQUAL 0)
    set(GIT_COMMIT_HASH "unknown")
else()
    # Mark builds from a tree with uncommitted changes to tracked files,
    # which the hash alone doesn't describe
    execute_process(
        COMMAND git diff --quiet HEAD --
        WORKING_DIRECTORY ${SOURCE_DIR}
        RESULT_VARIABLE git_dirty
        ERROR_QUIET
    )
    if(NOT git_dirty EQUAL 0)
        string(APPEND GIT_COMMIT_HASH "-dirty")
    endif()
endif()

configure_file(${IN} ${OUT} @ONLY)
