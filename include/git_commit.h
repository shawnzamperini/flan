#ifndef FLAN_GIT_COMMIT_H
#define FLAN_GIT_COMMIT_H

/**
* @file git_commit.h
* Version and git commit of the build, both written at build time by
* cmake/git_commit.cmake, so they stay right between cmake runs, unlike
* values in config.h.
*/
namespace Version
{
	/**
	* The date-based version, YEAR.MONTH.N, from the newest release tag
	* (vYEAR.MONTH.N) reachable from the commit built. Builds after a tag
	* add the number of commits since it and the commit, e.g.
	* 2026.12.0-14-g4c65d33, and "-dirty" if tracked files had uncommitted
	* changes. Without git or a release tag it falls back to the version in
	* CMakeLists.txt.
	*/
	extern const char* const version;

	/**
	* The git commit the library was built from, with "-dirty" appended
	* if tracked files had uncommitted changes, or "unknown" outside a git
	* repository.
	*/
	extern const char* const git_commit;
}

#endif
