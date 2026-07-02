#!/usr/bin/env bash
#
# push_to_github.sh — initialise git (if needed), commit the source-only
# snapshot of this repo, and push it to GitHub.
#
# The .gitignore already excludes the raw DepMap/PRISM data (~1 GB), the
# .venv (~822 MB), the trained model, and the large feature matrices. This
# script ADDS a hard safety guard: it refuses to commit if any staged file
# exceeds the size limit below, so a .gitignore mistake can never push a
# giant file to GitHub.
#
# USAGE
#   ./push_to_github.sh <github-remote-url> [branch]
#
#   <github-remote-url>   e.g. git@github.com:USERNAME/prism-ml-biomarker.git
#                         or   https://github.com/USERNAME/prism-ml-biomarker.git
#   [branch]              branch to push (default: main)
#
# EXAMPLES
#   ./push_to_github.sh git@github.com:akanksha/prism-ml-biomarker.git
#   ./push_to_github.sh https://github.com/akanksha/prism-ml-biomarker.git main
#
# Create the empty repo on GitHub first (github.com → New repository,
# no README/……/.gitignore — leave it empty), then run this from the repo root.

set -euo pipefail

# --- config -----------------------------------------------------------------
MAX_FILE_MB=50            # abort if any staged file is larger than this
COMMIT_MSG="${COMMIT_MSG:-AZ-628 feature-discovery pipeline: notebooks, figures, report}"

# --- args -------------------------------------------------------------------
REMOTE_URL="${1:-}"
BRANCH="${2:-main}"

if [[ -z "$REMOTE_URL" ]]; then
  echo "Enter your GitHub repository URL"
  echo "  (e.g. git@github.com:USERNAME/prism-ml-biomarker.git):"
  read -r REMOTE_URL
fi
if [[ -z "$REMOTE_URL" ]]; then
  echo "ERROR: no remote URL given. Aborting." >&2
  exit 1
fi

# --- must run from the repo root -------------------------------------------
if [[ ! -f "README.md" || ! -d "notebooks" ]]; then
  echo "ERROR: run this from the prism-ml-biomarker repo root" >&2
  echo "       (README.md and notebooks/ must be present)." >&2
  exit 1
fi

# --- init git if needed -----------------------------------------------------
if [[ ! -d .git ]]; then
  echo "==> Initialising a new git repository"
  git init -q
  git branch -M "$BRANCH"
else
  echo "==> git repository already present"
  git checkout -q -B "$BRANCH"
fi

# --- stage everything (respecting .gitignore) ------------------------------
echo "==> Staging files (.gitignore excludes raw data, .venv, model, feature matrices)"
git add -A

# --- SAFETY GUARD: refuse oversized staged files ---------------------------
echo "==> Checking staged files against the ${MAX_FILE_MB} MB limit"
too_big=""
while IFS= read -r f; do
  [[ -f "$f" ]] || continue
  sz=$(( $(wc -c < "$f") / 1048576 ))
  if (( sz >= MAX_FILE_MB )); then
    too_big+="  ${sz} MB  ${f}"$'\n'
  fi
done < <(git diff --cached --name-only)

if [[ -n "$too_big" ]]; then
  echo "" >&2
  echo "ABORTING: these staged files exceed ${MAX_FILE_MB} MB:" >&2
  echo "$too_big" >&2
  echo "They should be in .gitignore. Unstage them (git reset <file>) or add" >&2
  echo "them to .gitignore, then re-run. Nothing has been committed or pushed." >&2
  exit 1
fi

# --- show what will be committed -------------------------------------------
n_files=$(git diff --cached --name-only | wc -l | tr -d ' ')
total_kb=$(git diff --cached --name-only | while read -r f; do [[ -f "$f" ]] && wc -c < "$f"; done | awk '{s+=$1} END{printf "%d", s/1024}')
echo ""
echo "==> Ready to commit ${n_files} files (~${total_kb} KB total):"
git diff --cached --name-only | sed 's#/.*##' | sort | uniq -c | sed 's/^/     /'
echo ""
read -r -p "Proceed with commit and push to '${REMOTE_URL}' (branch ${BRANCH})? [y/N] " ok
[[ "$ok" == "y" || "$ok" == "Y" ]] || { echo "Cancelled. Nothing pushed."; exit 0; }

# --- commit -----------------------------------------------------------------
if git diff --cached --quiet; then
  echo "==> Nothing new to commit (working tree matches last commit)"
else
  git commit -q -m "$COMMIT_MSG"
  echo "==> Committed: $COMMIT_MSG"
fi

# --- set / update remote ----------------------------------------------------
if git remote get-url origin >/dev/null 2>&1; then
  git remote set-url origin "$REMOTE_URL"
else
  git remote add origin "$REMOTE_URL"
fi
echo "==> Remote 'origin' = $REMOTE_URL"

# --- push -------------------------------------------------------------------
echo "==> Pushing to origin/${BRANCH}"
git push -u origin "$BRANCH"

echo ""
echo "Done. View it at: ${REMOTE_URL%.git}"
