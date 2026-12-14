# AGENTS.md

## Git workflow

Use the primary `main` checkout. Check path, branch, HEAD, index and
worktree before Git changes. Report an unexpected branch and preserve all
edits. Branch or worktree creation and switching, commits and pushes require
explicit approval. After Git operations, report the branch, remaining edits
and synchronization with GitHub.

## Ecosystem orientation

For cross-repository development, read the local [Gfactory agent overview](../gfactory/docs/agent-overview.md)
and the applicable `AGENTS.md` in each affected owner repository before editing
that repository. Read the relevant owner contract and current source. Keep
private coordination material out of builds, tests, runtime, public evidence
and website rendering.

## Local responsibility

gtools owns the reviewed public documentation snapshot and separately approved
release artifacts. It does not own gsuite analysis source or numerical methods.
Read [README.md](README.md) for the publishing contract.

## Website changes and checks

Edit gsuite website content in its owning development checkout. When that
checkout is available, run `python tools/build/prepare_public_site.py --sync-to ../gtools`
from gsuite; it validates the allowlist and links before synchronizing. Do not
hand-edit generated site HTML or copy the private gsuite `_site` tree.
The updater manages `site/`, README.md and the Pages workflow, and preserves
this AGENTS.md. If the source checkout is unavailable, review the snapshot
and report needed source corrections; do not invent a render/build dependency.
Use `git diff --check` for local edits. No native build is needed.

Preserve unrelated changes. A push to `main` affecting `site/` or the Pages
workflow deploys the website only. Keep private source, reports and archive
content out of `site/`.
