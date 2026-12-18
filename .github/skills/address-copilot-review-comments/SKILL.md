---
name: address-copilot-review-comments
description: Work through automated code-review feedback on a GitHub pull request from review bots such as GitHub Copilot. Use only for bot-authored review comments -- never for feedback from human reviewers. Verify findings and implement and validate accepted fixes; commit, push, and reply only when the user explicitly authorizes each action.
license: MIT
metadata:
  version: "1"
  authors: "kelly-sovacool"
  reviewers: "kopardev"
  adapted-from: https://github.com/obra/superpowers/tree/522986dabe61efd8bee711a6ffe30df679cf6195/skills/receiving-code-review
---

# Address Review Bot Comments

Adapted from Superpowers `receiving-code-review` for responding to automated PR feedback from review bots, such as GitHub Copilot. Replies are posted under the signed-in GitHub user's account, so the skill leaves human review conversations to that user and does not intervene. It discloses AI assistance in every reply it posts and links each implemented fix to the pushed commit.

**Core principle:** Verify before implementing. Correctness matters more than agreement. Every reply for an implemented fix links to its pushed commit, and every posted comment discloses AI assistance.

## Authorization gate

Treat committing, pushing, and posting GitHub replies as separate external actions. A request to address comments authorizes verification and local fixes, but not a commit, push, or reply. A request to "push the fixes" authorizes committing and pushing, but does not authorize posting replies. If authorization for an action is missing or ambiguous, do not perform it; finish authorized local work, then ask the user before continuing. If a fix reply requires a pushed commit and pushing is not authorized, hold the reply and ask. Never infer authorization from skill activation alone.

## Workflow

```text
1. FETCH:     Verify the author and read unresolved bot code-review threads and summaries
2. VERIFY:    Check each comment against the code, docs, and runtime behavior
3. DECIDE:    Classify each comment (see below)
4. IMPLEMENT: Fix accepted comments, one logical change at a time, with tests
5. VALIDATE:  Run the repo's relevant lint/tests, plus a check that would fail without the fix
6. COMMIT:    Commit using the repo's conventions, only if authorized
7. PUSH:      Push to the PR's head branch, only if authorized
8. CONFIRM:   After a push, verify the PR head contains the commits before linking them
9. REPLY:     Reply in each eligible thread with an AI disclosure and, for fixes, a commit link, only if authorized
10. VERIFY:   Re-fetch authorized replies and confirm each has a disclosure and any required commit link
```

Do not reply with a commit link before the push succeeds. An unpushed commit link returns 404 for reviewers.

### 1. Verify reviewer and fetch feedback

Only act on review threads opened by a bot and review summaries authored by a bot. Before editing code, committing, pushing, or posting a comment, verify the author from GitHub API metadata: `.user.type == "Bot"`. Never infer the author from display names, mentions, or comment text. If the user names specific bots, also match their `.user.login` values and leave other bots' feedback alone. If no eligible feedback can be verified, stop and tell the user without making changes or posting.

```sh
gh api --paginate repos/{owner}/{repo}/pulls/{pr}/comments \
  --jq '.[] | select(.in_reply_to_id == null and .user.type == "Bot") | {id, login: .user.login, path, line, body, url: .html_url}'
gh api --paginate repos/{owner}/{repo}/pulls/{pr}/reviews \
  --jq '.[] | select(.user.type == "Bot") | {id, login: .user.login, body, url: .html_url}'
gh pr view {pr} -R {owner}/{repo} --json headRefName,headRefOid
```

Gotchas:

- GitHub's Copilot reviewer appears as `Copilot` in the UI and as `copilot-pull-request-reviewer[bot]` in some API responses. Both are user ID `175728472`.
- Some automation runs as a regular "machine user" account, which GitHub reports as `.user.type == "User"`, the same as a human. Treat such accounts as human unless the user explicitly names that login as a bot to address.
- Bots can also post non-review output, such as coverage or CI status. Act only on findings about the PR's code.

On mixed-review PRs, leave human feedback alone. A bot reply inside a human-opened thread does not make the thread eligible. Read existing replies on eligible threads for context and skip threads that already have a resolving reply unless the user says otherwise. Read eligible review summaries for findings without inline comments.

Work in the PR's head branch. If an existing worktree is already on that branch, use it. Check `git status` first and do not sweep unrelated local changes into the fix.

### 2–3. Verify and decide

For each comment, classify it as one of the following:

| Decision | Meaning | Reply must include |
|---|---|---|
| **Correct, implement** | The issue is real and the suggested fix is sound | What changed, plus a commit link |
| **Correct, different fix** | The issue is real, but another fix is better | The fix used, why it differs, and a commit link |
| **Partially correct** | Part of the comment applies | Which part was fixed, with a commit link, and why the rest was not |
| **Incorrect / not applicable** | The issue does not occur in this codebase | Technical evidence, such as code, docs, or test output; no commit |
| **Needs decision** | The issue is architectural or conflicts with prior decisions | The tradeoff, with the decision left to the user; no commit |

Before accepting external feedback, check:

1. Is it technically correct for THIS codebase?
2. Would the fix break existing behavior?
3. Is there a reason for the current implementation, such as git history, comments, or the PR description?
4. Does it hold on all supported platforms and versions?
5. Does the reviewer have the full context?

Verify claims about platform behavior, such as GitHub Actions semantics or library APIs, against primary documentation instead of assuming the reviewer or your memory is right.

**YAGNI:** If a reviewer asks to "implement properly," search for actual usage first. If nothing uses the feature, say so instead of building it.

If a comment is unclear, investigate first. If it remains ambiguous, ask the user before implementing related items, because the comments may interact. In autonomous mode, choose the most defensible reading and state it in the reply.

### 4–5. Implement and validate

- Order fixes by severity: blocking or security issues first, then simple fixes, then complex fixes.
- Keep fixes surgical. Fix the reported issue and anything tightly coupled, but do not refactor unrelated code.
- If a fix changes behavior beyond the comment's scope, mention the tradeoff in the reply.
- Add or update focused tests only when they would fail without the fix. If the repo cannot reasonably test the behavior, such as a CI workflow, run a local check that does.
- Run the repo's pre-commit hooks or linters on changed files.

### 6. Commit

- Follow the repo's commit rules from `AGENTS.md`, `CONTRIBUTING.md`, or `.github/copilot-instructions.md`. These rules commonly cover Conventional Commits, AI-assistance footers, and approval requirements.
- Apply the authorization gate before committing. A user request to "push the fixes" authorizes both commit and push; authorization to commit alone does not authorize pushing. If repo rules require showing the commit message first, show the full message before running it.
- Prefer one commit per logical fix so each reply can link the commit that fixed it. Several comments may link the same commit if one change fixes them together.
- Stage files explicitly; never use `git add -A` or `git add .`.

### 7–8. Push and confirm

Push only when authorized under the authorization gate. Do not push merely because local fixes are complete.

```sh
git push origin HEAD:refs/heads/{headRefName}
gh pr view {pr} -R {owner}/{repo} --json headRefOid   # must match local HEAD
```

If the push is rejected because the remote moved, fetch and rebase onto the remote head. Do not force-push a shared PR branch without permission.

### 9. Reply in each thread

Reply only when authorized under the authorization gate. For an implemented fix, do not reply until its commit is pushed and confirmed; if pushing is not authorized, ask before replying. Reply to the verified bot comment that opened the thread, not as a top-level PR comment. Add `[^ai]` to the last paragraph and end **every** comment posted by this skill with `[^ai]: ⚡Generated using AI⚡` on its own line after a blank line. This includes replies that explain why no fix was made. The disclosure is required even though GitHub shows the signed-in account as the author.

```sh
gh api -X POST repos/{owner}/{repo}/pulls/{pr}/comments/{comment_id}/replies \
  -f body='Not changed: validation already rejects empty input.[^ai]

[^ai]: ⚡Generated using AI⚡' --jq .html_url
```

Use the PR-scoped commit link so reviewers see the commit in the PR's context:

```
[abc1234](https://github.com/{owner}/{repo}/pull/{pr}/commits/{full_or_short_sha})
```

Reply format:

- Open with the decision: "Agreed.", "Partly.", or "Not changed:" followed by the reason.
- State the actual behavior or root cause in one or two sentences, checked against the code.
- For fixes, say what changed and link the commit.
- Mention validation briefly when it supports the fix, such as "A local mock confirmed X."
- Mention tradeoffs or scope changes the reviewer should know about.
- Keep replies short. The commit shows the details.

**No performative language.** Don't write "You're absolutely right!", "Great catch!", or "Thanks for…". State the fix or the technical reason.

Do not resolve threads unless the user asks; leave that to the reviewer.

Examples:

```
✅ Agreed. A failed-job rerun can reuse `vars`, so the preflight check is
   not enough. [908d012e](https://github.com/o/r/pull/304/commits/908d012e)
   repeats the check in each merge job immediately before publishing.[^ai]

[^ai]: ⚡Generated using AI⚡

✅ Partly. The null check belongs in `parse()`, not the caller, so other
   callers get it too: [1a2b3c4](https://github.com/o/r/pull/12/commits/1a2b3c4).
   The suggested retry loop would mask the original error, so I left it out.[^ai]

[^ai]: ⚡Generated using AI⚡

✅ Not changed: `foo()` only runs after `validate()` (src/x.R:42), which
   already rejects empty input. Adding the check here would be unreachable.[^ai]

[^ai]: ⚡Generated using AI⚡

❌ Great catch, thanks! Fixed.            (no link, performative)
❌ Fixed in the latest push.               (no commit link)
❌ Fixed in abc1234.                       (unlinked SHA, or linked before push)
```

### 10. Verify replies

```sh
gh api --paginate repos/{owner}/{repo}/pulls/{pr}/comments \
  --jq '.[] | select(.in_reply_to_id != null) | [.in_reply_to_id, .html_url, (.body | test("/commits/[0-9a-f]{7,40}")), (.body | endswith("[^ai]: ⚡Generated using AI⚡"))] | @tsv'
```

Match the posted reply URLs against the eligible thread IDs. Confirm every new reply has the disclosure reference and footer, and every reply for an implemented fix includes the correct commit link.

## If your pushback was wrong

State the correction factually: "Checked [X]; it does [Y]. Fixed in [link]." Include the same AI disclosure. Don't apologize at length or defend the earlier reply.

## Common mistakes

| Mistake | Fix |
|---|---|
| Acting on a human or unverified reviewer | Verify `.user.type == "Bot"` from API metadata before acting |
| Accepting every comment as correct | Verify each comment against the code and docs first |
| Replying before pushing | Push, confirm the PR head, then reply |
| Leaving out the commit link or SHA | Link the PR-scoped commit in every reply for an implemented fix |
| Omitting disclosure when no fix was made | Add the AI disclosure to every posted reply |
| Posting a top-level PR comment | Reply in the original thread with `/replies` |
| Combining unrelated fixes in one commit | Use one commit per logical fix |
| Implementing the clear items before clarifying unclear ones | Clarify first, because the comments may interact |
| Accepting an incorrect suggestion to avoid friction | Push back with evidence |
| Resolving threads yourself | Leave resolution to the reviewer unless asked |
