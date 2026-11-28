#ifndef FLAN_GIT_COMMIT_H
#define FLAN_GIT_COMMIT_H

namespace Version
{
	/**
	* The git commit the library was built from, with "-dirty" appended
	* if tracked files had uncommitted changes, or "unknown" outside a git
	* repository. Written at build time (cmake/git_commit.cmake), so it
	* stays right between cmake runs, unlike a value in config.h.
	*/
	extern const char* const git_commit;
}

#endif
