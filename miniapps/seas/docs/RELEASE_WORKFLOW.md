# SEAS-MFEM: private development, public releases

## Two repositories

| Repository | Visibility | Holds |
|---|---|---|
| `chunhuizhao478/seas-mfem-dev` | private | everything: `main`, every research branch, all history |
| `chunhuizhao478/seas-mfem` | public | `main` and release tags only |

Both share one git history. The public `main` is always an earlier (or the same) commit of the private `main`.

## Every checkout (Mac and clusters)

```bash
git clone git@github.com:chunhuizhao478/seas-mfem-dev.git
git remote add public git@github.com:chunhuizhao478/seas-mfem.git
```

`origin` is the private repository. Commits, pushes, cluster pulls and job guards all use `origin`, as before.

## The rule

The private `main` holds only work that is ready to be public. Unpublished work stays on its feature branch until the paper is submitted. With this rule, pushing `main` to the public repository can never expose research code.

## Publishing a feature

1. When the paper is submitted, merge the feature branch into `main` in the private repository (review first, as for every commit).
2. Tag the release on `main`: `git tag -a v1.1 -m "..."` and push it to `origin`.
3. Run `miniapps/seas/tools/publish_public.sh v1.1`. The script checks that the checkout is clean, that `main` equals `origin/main`, and that `public/main` is an ancestor of `main` (a fast-forward). It shows the commits, asks you to type `publish`, then pushes `main` and the tag to the public repository only.
4. If the Zenodo GitHub integration is on, the tag gets a software DOI automatically.

## Contributions from outside

A pull request merged on the public repository is brought back to the private one:

```bash
git checkout main
git fetch public
git merge public/main
git push origin main
```

This is the only direction public → private. `publish_public.sh` refuses to push while `public/main` has commits that `main` lacks.

## Never

- push a research branch to `public`;
- commit on the public repository except by merging a pull request;
- rewrite or force-push `main` in either repository.
