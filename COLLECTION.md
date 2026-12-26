# Several publications in one APP repository

APP 1.1.0 describes one paper per repository: `AGENTS.md` sits at the root, and a release is the tuple `(repo_url, tag, commit, tree)`. It has no rule for a repository with several papers. This repository uses the protocol as it stands, with the conventions below.

## Conventions

1. **A paper folder is a publication root.** `papers/<slug>/` contains everything APP asks for at `<repo-root>`. All paths in its files are relative to that folder, and it uses nothing outside it. A comparison with an experiment is a publication of the same kind in `reproductions/<slug>/`, with the additions in [reproductions/README.md](reproductions/README.md). What follows holds for both, with `reproductions/` in place of `papers/`.
2. **The root is an index.** The root `AGENTS.md` has no APP frontmatter, so no tool mistakes the collection for a paper. It sends the agent to the right folder.
3. **A release tag points to the folder alone.** `git subtree split` makes a commit whose root is the paper folder. The tag `<slug>-v<version>` names that commit.

The third point is what makes a paper verifiable. Someone who checks out the tag finds `AGENTS.md` at the root and nothing from the other papers, as APP requires:

```sh
git clone --branch <slug>-v0.1.0 https://github.com/LionSR/physics
```

The commit and tree in `APP_PUBLICATION.json` are those of the split commit. Its tree equals the tree of `papers/<slug>` on `main`, so both views of the paper can be compared by hash:

```sh
git rev-parse <slug>-v0.1.0^{tree} <commit on main>:papers/<slug>
```

## Where this departs from the protocol

- APP requires `version` to equal the tag when the tag is not of the form `vX.Y.Z`. Here `version` is `0.1.0` and the tag is `<slug>-v0.1.0`.
- `repo_url` no longer identifies a paper. The pair `(repo_url, tag)` still does.
- Tools that take the latest release of a repository, including registries, will see the latest release of any paper. They need the tag.

A later version of APP could cover this case with an optional `path` in the manifest and a tag prefix.

## Add a paper or a reproduction

1. Create `papers/<slug>/` or `reproductions/<slug>/` with the APP layout. The slug is short, lowercase and permanent.
2. Run `python scripts/check.py --write`. It checks every folder and updates the tables in `README.md`.
3. Open a pull request.

## Release

A release needs the approval of its authors.

```sh
git tag -a <slug>-v0.1.0 -m "<title>" "$(git subtree split --prefix=papers/<slug> main)"
git push origin <slug>-v0.1.0
```

Then validate the checkout of the tag and attach `APP_PUBLICATION.json` to the GitHub release, as APP describes.
