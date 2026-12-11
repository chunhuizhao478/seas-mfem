#!/bin/bash
# Publish the private main (and optionally one tag) to the public SEAS-MFEM repo.
#
#   origin = git@github.com:chunhuizhao478/seas-mfem-dev.git   (private, all branches)
#   public = git@github.com:chunhuizhao478/seas-mfem.git       (public, main + release tags)
#
# Usage, from a checkout of the private repo:
#   miniapps/seas/tools/publish_public.sh            # push main only
#   miniapps/seas/tools/publish_public.sh v1.1       # push main and the existing tag v1.1
#
# Refuses unless: the checkout is clean, local main equals origin/main, and
# public/main is an ancestor of main (so the push is a fast-forward and
# nothing on the public side is lost).  Only main and the named tag are pushed;
# no other branch ever goes to the public repo.
set -euo pipefail
TAG=${1:-}
cd "$(git rev-parse --show-toplevel)"

git remote get-url public >/dev/null 2>&1 \
  || { echo "ERROR: no 'public' remote (git remote add public git@github.com:chunhuizhao478/seas-mfem.git)"; exit 2; }
[ -z "$(git status --porcelain --untracked-files=no)" ] \
  || { echo "ERROR: uncommitted changes"; git status --short; exit 2; }

git fetch -q origin main
git fetch -q public main
[ "$(git rev-parse main)" = "$(git rev-parse origin/main)" ] \
  || { echo "ERROR: local main $(git rev-parse --short main) != origin/main $(git rev-parse --short origin/main); pull or push first"; exit 2; }
git merge-base --is-ancestor public/main main \
  || { echo "ERROR: public/main has commits that main lacks (someone committed on the public side)."
       echo "       Merge them first:  git merge public/main  on main, push to origin, then rerun."; exit 2; }

N=$(git rev-list --count public/main..main)
echo "public/main $(git rev-parse --short public/main) -> main $(git rev-parse --short main): $N new commit(s)"
git log --oneline public/main..main | head -50
if [ -n "$TAG" ]; then
  git rev-parse -q --verify "refs/tags/$TAG" >/dev/null || { echo "ERROR: tag $TAG does not exist"; exit 2; }
  git merge-base --is-ancestor "$TAG" main || { echo "ERROR: tag $TAG is not on main"; exit 2; }
fi
read -r -p "Push these to the PUBLIC repo? Type 'publish' to continue: " ans
[ "$ans" = "publish" ] || { echo "aborted"; exit 1; }

git push public main:main
if [ -n "$TAG" ]; then git push public "refs/tags/$TAG"; git push origin "refs/tags/$TAG"; fi
echo "done: public/main = $(git rev-parse --short main)${TAG:+, tag $TAG}"
