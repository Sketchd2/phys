# The cloud session cap (researched 2026-12-19)

Research only; no code changed. Searches were made in general terms only. No account, organisation, repository or
session id went into any request.

## The error as observed

- **When:** 2026-12-19. New Claude Code cloud sessions were refused from the start, and this lasted for more than an hour.
- **Message:** "Too many tasks at once. Try again in a few minutes."
- **Fields:** `provision_error_category: rate_limited` and `provision_limit_category: org_container_limit`.
- **Load at the time:** about 10 sessions held cloud machines, the orchestrator plus 9 measurement runs.
- **For comparison:** in late November and early December the same account ran 30 or more at once. STATE.md records a
  WORKER COUNT of 31, 35, 37 and 38 around 2026-11-17/18. So the cap in force on 12-19 is at or below about 10 for
  this organisation. On 11-18 it was above 38, or it did not exist.

## What the sources say

### This environment's own documentation (`read_documentation`, 2026-12-19)

- The index has no page on concurrency, session counts or org limits. Its topics are github.access, connectors.add,
  connectors.tool_off, environment.secrets/network/dependencies/setup_script, session.resources, session.permissions
  and remote_control.setup.
- `session.resources` covers only a full disk, memory or time limits within one session: "Free what you created first
  ... a new session starts on a fresh machine." It says nothing about how many sessions may run.

### Claude Code docs: https://code.claude.com/docs/en/claude-code-on-the-web (fetched 2026-12-19, no "updated" date)

- Verbatim: "Cloud sessions are available on Pro, Max, Ultra, and Team plans, and for Enterprise users with a seat that
  includes Claude Code."
- Verbatim: "It counts toward your plan's usage limits alongside the rest of your Claude and Claude Code usage, and
  there's no separate charge for the cloud VM."
- Verbatim: "Run tasks in parallel: each `--cloud` command creates its own cloud session that runs independently". No
  number is given.
- Limitations section (from the fetch tool's summary of the part past its verbatim window, so not verbatim): cloud
  sessions "share rate limits with all other Claude and Claude Code usage within your account. Running multiple tasks
  in parallel consumes more rate limits proportionately."
- Troubleshooting, "Session creation failed" (same summary caveat): this means "Claude Code could not allocate a VM for
  the session". The advice is to check status.claude.com and retry after a minute, "as capacity is provisioned on
  demand."
- **The page states no number for concurrent sessions, tasks or containers. It does not mention "Too many tasks at
  once" or `org_container_limit`.**

### Claude Code docs: https://code.claude.com/docs/en/cloud-environments (fetched 2026-12-19)

- Resource limits (summary caveat): "approximate resource ceilings that may change over time: 4 vCPUs, 16 GB of RAM,
  30 GB of disk". These limits apply to each VM, not to how many VMs may run.
- "Rate limiting and abuse prevention" by the outbound proxy is listed, with no values given.
- Organisation settings named: Organization settings > Cloud environments
  (https://claude.ai/admin-settings/cloud-environments) and Organization settings > Claude Code
  (https://claude.ai/admin-settings/claude-code). Neither is described as holding a concurrency setting.
- The only dated change in December is unrelated. Verbatim: "Starting the week of December 14, 2026, some Claude API
  calls your code makes with another organization's credential fail in Anthropic-hosted sessions with None or Limited
  network access" (HTTP 403, "Access restricted by network policy"). This is a network restriction, not a session cap.

### Claude Code changelog: https://code.claude.com/docs/en/changelog (via search, 2026-12-19)

- There is no December 2026 entry about remote or cloud session limits.
- Nearby limit changes all concern other things:
  - 2026-12-16: the default for concurrent **subagents within a session** went from 20 to 64 (32 with 4 GB of memory or
    less), set by `CLAUDE_CODE_MAX_CONCURRENT_SUBAGENTS`.
  - v2.1.334 (2026-12-01): the VS Code grouped-sessions limit went from 1,000 to 10,000.
  - Remote Control UI changes on 12-10 and 12-15.

### Anthropic GitHub: https://github.com/anthropics/claude-code/issues/115440

- **Title:** "[FEATURE] Publish concurrency and task quotas, and label limit errors by type".
- **Status:** opened 2026-12-08, open, labels area:claude-code-web and area:docs, in the Backlog column.
- Verbatim: the docs mention a "limit for tasks Claude can work on at the same time" but "they give no number"; "The
  docs publish no number for concurrent tasks or tasks per day"; "Limit errors do not clearly say which kind of limit
  was hit."
- The fetch showed no Anthropic staff reply, but the comments did not render, so this is not confirmed. The issue does
  not quote our error string.
- This is a third party's account of the docs, written eleven days before this incident. It agrees with what I read.

### Changelog post: https://claude.com/changelog/claude-code-cloud-sessions-generally-available

- This appeared in search: cloud sessions became generally available, for Pro, Max, Team and eligible Enterprise seats.
- I did not fetch it. The snippet gives no concurrency limit.

### Third-party material (not authoritative)

- https://www.sinatra.dev/blog/coding-agent-tasks-at-once-limits: according to the search engine's summary, it lists
  Claude Code on the web's tasks-at-once limit as "Not published". The page itself could not be fetched because the
  host is blocked by this environment's network policy.
- I found no page anywhere, Anthropic's or anyone else's, containing "Too many tasks at once" or `org_container_limit`.

## Is a change documented, and when?

**No.** No Anthropic source I reached documents a cap on concurrent cloud sessions or containers per organisation or per
plan. None documents a change to one in November or December 2026, and none states its value.

The only evidence of a change is our own: 30 to 38 concurrent sessions ran in November, and on 12-19 about 10 were
refused. It could be one of several things, and nothing published tells them apart:

- a new or lowered per-organisation cap
- a cap that scales with plan or seats
- a temporary capacity throttle, since the docs say "capacity is provisioned on demand"
- a limit that counts something other than running sessions, such as paused-but-unreclaimed VMs or idle sessions
  still holding a container

The error's own fields name the category, `org_container_limit` under `rate_limited`. That means a per-organisation
container count, not a usage or token limit.

## What the owner can do, as the sources state it

- **Wait and retry.** The error says "Try again in a few minutes", and the docs' advice for provisioning failures is to
  check status.claude.com and retry after a minute.
- **Free containers.** Archive idle or finished sessions. If the limit counts containers, a session that is idle but
  not archived probably still counts. That is an inference; no source says so.
- **Check the status page,** https://status.claude.com (status.anthropic.com redirects there), for an incident covering
  19 December.
- **Check the organisation settings** at https://claude.ai/admin-settings/claude-code and
  https://claude.ai/admin-settings/cloud-environments. The docs describe no concurrency setting on either.
- **Run off Anthropic's VMs.** The docs offer Remote Control (sessions on one's own machine) and self-hosted
  environments as alternatives to Anthropic-hosted VMs. A self-hosted pool would presumably not count against a
  container limit on Anthropic's side. That is not stated.
- **Ask Anthropic support** for the cap's value and whether it can be raised: https://support.claude.com (the in-app
  help chat). The plan-usage article I tried
  (support.claude.com/en/articles/9267304-about-team-and-enterprise-plan-usage) returned 404.
- **Add to the public request** for published concurrency quotas,
  https://github.com/anthropics/claude-code/issues/115440, if the owner wants to.

## What I could not find or read

- **status.claude.com:** not readable here because its host is outside this environment's network allowlist. I don't
  know whether there was an incident on 12-19. A search summary of a snapshot taken up to 2026-12-18 17:00 UTC showed
  Claude Code operational from 12-12 to 12-17, with a 12-07 outage from 07:16 to 08:09 UTC across claude.ai, the API
  and Claude Code. That is unverified.
- **Support-centre pages on Claude Code limits:** the one URL found returned 404, and I found no other.
- **The cap's value:** no source states it.
- **Whether the cap depends on plan, seats or organisation:** not stated.
- **When the cap was introduced or changed:** not stated.
- **Whether paused, idle or unarchived sessions count towards it:** not stated.
- The tail of both docs pages came back as a summary rather than verbatim text. The passages marked with a summary
  caveat above should be re-read on the live page before anyone quotes them.

## Open questions for the owner (to put to Anthropic support)

1. What is the per-organisation container limit for this plan, and was it introduced or lowered between early December
   and 12-19?
2. Do paused, idle or unarchived cloud sessions count against it?
3. Can it be raised, by a plan change or on request?
4. Does a self-hosted environment's pool count against it?
